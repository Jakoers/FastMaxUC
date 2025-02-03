#pragma once
#include "config.h"
#include "Timer.hpp"
#include "prob.hpp"

#include <string_view>
#include <vector>
#include <numeric>
#include <algorithm>

#include <queue>

#include <span>
#include <optional>

#include <cassert>

namespace GraphNameSpace
{

using vID_t = unsigned int;

struct edgeEle
{
    vID_t  v;
    prob_t p;

    edgeEle(vID_t v = 0U, prob_t p = PROB0) : v(v), p(p) {}

    // bool operator<(edgeEle const &rhs) const noexcept
    // {
    //     return (p == rhs.p) ? v < rhs.v : p > rhs.p;
    // }

    // bool operator>(edgeEle const &rhs) const noexcept
    // {
    //     return (p == rhs.p) ? v < rhs.v : p < rhs.p;
    // }

    bool operator<(edgeEle const &rhs) const noexcept
    {
        return this->v < rhs.v;
    }

    bool operator>(edgeEle const &rhs) const noexcept
    {
        return this->v > rhs.v;
    }

    bool operator==(edgeEle const &rhs) const noexcept
    {
        return p == rhs.p && v == rhs.v;
    }
};

static inline bool probLess(edgeEle const &lhs, edgeEle const &rhs) noexcept
{
    return lhs.p == rhs.p ? lhs.v < rhs.v : lhs.p < rhs.p;
}

static inline bool probGreater(edgeEle const &lhs, edgeEle const &rhs) noexcept
{
    return lhs.p == rhs.p ? lhs.v < rhs.v : lhs.p > rhs.p;
}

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

class edge_iterator
{
public:
    edge_iterator(std::vector<edgeEle>::iterator begin, size_t size) :
    cur(begin), end(begin + size)
    {
    }

    auto &operator++()
    {
        assert(cur != end);
        ++cur;
        return *this;
    }

    auto operator++(int)
    {
        assert(cur != end);
        auto tmp = *this;
        ++(*this);
        return tmp;
    }

    auto &operator*() { return *cur; }

    auto operator->() { return &(*cur); }

    auto operator-(std::vector<edgeEle>::iterator rhs) const
    {
        return cur - rhs;
    }

    auto operator-(edge_iterator rhs) const { return cur - rhs.cur; }

    operator bool() const { return cur != end; }

    operator std::vector<edgeEle>::iterator() const { return cur; }

private:
    std::vector<edgeEle>::iterator cur;
    std::vector<edgeEle>::iterator end;
};

class edge_const_iterator
{
public:
    edge_const_iterator(std::vector<edgeEle>::const_iterator begin,
    size_t size) : cur(begin), end(begin + size)
    {
    }

    auto &operator++()
    {
        assert(cur != end);
        ++cur;
        return *this;
    }

    auto operator++(int)
    {
        assert(cur != end);
        auto tmp = *this;
        ++(*this);
        return tmp;
    }

    auto &operator*() const { return *cur; }

    auto operator->() const { return &(*cur); }

    auto operator-(std::vector<edgeEle>::const_iterator rhs) const
    {
        return cur - rhs;
    }

    auto operator-(edge_const_iterator rhs) const { return cur - rhs.cur; }

    operator bool() const { return cur != end; }

    operator std::vector<edgeEle>::const_iterator() const { return cur; }

private:
    std::vector<edgeEle>::const_iterator cur;
    std::vector<edgeEle>::const_iterator end;
};

class UncertainGraph
{
    friend UncertainGraph readFromFile(std::string_view filename);
    // friend UncertainGraph readFromFile_b(std::string_view filename);
    friend void saveToFile(UncertainGraph const &g, std::string_view filename);

public:
    enum class SortBy
    {
        Probability,
        VertexID
    };

    vID_t V;

    std::vector<vID_t>   vertices;
    std::vector<edgeEle> edges;
    std::vector<size_t>  begins;
    std::vector<size_t>  degrees;
    SortBy               sortFlag;

    std::vector<unsigned int> topTauDegree;
    std::vector<unsigned int> topCoreNumber;
    std::vector<unsigned int> color;

    unsigned int degeneracy;
    unsigned int maxCoreNumber;
    unsigned int maxColor;

    UncertainGraph(vID_t _V, decltype(edges) &&_edges,
    decltype(begins) &&_begins, decltype(degrees) &&_degrees) :
    V(_V), edges(_edges), begins(_begins), degrees(_degrees),
    sortFlag(SortBy::Probability)
    {
        // FIXME: 支持一下0号点？
        vertices.resize(V - 1);
        std::iota(vertices.begin(), vertices.end(), 1U);
        topCoreNumber.resize(0);
    }

    auto getVertexDegree(vID_t v) const { return degrees[v]; }

    auto getEdgesOf(vID_t v)
    {
        return std::span<edgeEle>(edges.begin() + begins[v], degrees[v]);
    }

    auto getEdgesOf(vID_t v) const
    {
        return std::span<edgeEle const>(edges.begin() + begins[v], degrees[v]);
    }

    auto getEdgesOf_it(vID_t v)
    {
        return edge_iterator(edges.begin() + begins[v], degrees[v]);
    }

    auto getEdgesOf_it(vID_t v) const
    {
        return edge_const_iterator(edges.begin() + begins[v], degrees[v]);
    }

    void induceByVertice(std::vector<vID_t> &&verticesRemain)
    {
        std::vector<bool> remain(V, false);
        for (auto v : verticesRemain) remain[v] = true;

        // int newMaxDegree = 0;
        for (auto i : verticesRemain)
        {
            auto b      = edges.begin() + begins[i];
            auto e      = b + degrees[i];
            auto newEnd = std::remove_if(
            b, e, [&remain](edgeEle const &e) { return !remain[e.v]; });
            degrees[i] = newEnd - b;
        }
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
    constexpr std::optional<std::vector<edgeEle>::iterator> isNeighbor(
    vID_t v, vID_t u) noexcept
    {
        // 二分搜索的效果不好
        auto it = edges.begin() + begins[v];
        auto e  = it + degrees[v];
        while (it != e)
        {
            if (it->v == u) return it;
            ++it;
        }

        return std::nullopt;
    }

    constexpr std::optional<std::vector<edgeEle>::const_iterator> isNeighbor(
    vID_t v, vID_t u) const noexcept
    {
        return const_cast<UncertainGraph *>(this)->isNeighbor(v, u);
    }

    std::optional<std::vector<edgeEle>::const_iterator> isNeighbor_binary(
    vID_t v, vID_t u) const noexcept
    {
        assert(sortFlag == SortBy::VertexID);
        auto b  = edges.begin() + begins[v];
        auto e  = b + degrees[v];
        auto it = std::lower_bound(
        b, e, u, [](edgeEle const &a, vID_t u) { return a.v < u; });

        if (it != e && it->v == u) return it;
        else return std::nullopt;
    }

    std::optional<std::vector<edgeEle>::iterator> isNeighbor_binary(
    vID_t v, vID_t u) noexcept
    {
        assert(sortFlag == SortBy::VertexID);
        auto b  = edges.begin() + begins[v];
        auto e  = b + degrees[v];
        auto it = std::lower_bound(
        b, e, u, [](edgeEle const &a, vID_t u) { return a.v < u; });

        if (it != e && it->v == u) return it;
        else return std::nullopt;
    }

    /**
     * @brief Get vertex u and v's common neighbors. sortFlag should be
     * VertexID.
     *
     * @param u
     * @param v
     * @return std::vector<edgeEle>
     */
    // std::vector<edgeEle> getCommomNeighbors(vID_t u, vID_t v) const;

    void calTopDgrAndrmvLowProb(prob_t tau)
    {
        topTauDegree.resize(V);
        for (auto v : vertices)
        {
            auto d  = 0U;
            auto q  = PROB1;
            auto it = getEdgesOf_it(v);
            for (; it; it++)
            {
                q *= it->p;
                if (q < tau) break;
                d++;
            }
            topTauDegree[v] = d;
            for (; it; it++)
            {
                if (it->p < tau)
                {
                    degrees[v] = (it - edges.begin()) - begins[v];
                    break;
                }
            }
        }
    }

    /**
     * @brief Get vertex v's top tau degree. edges[v] should be sorted in
     * descending order of probability.
     *
     * @param v
     * @param tau
     * @param deleted
     * @return std::size_t
     */
    unsigned int getTopTauDegree(
    vID_t const v, prob_t const tau, std::vector<bool> const &deleted) const
    {
        auto d = 0U;
        auto q = PROB1;
        for (auto [v, p] : getEdgesOf(v))
        {
            if (deleted[v]) continue;
            q *= p;
            if (q < tau) break;
            ++d;
        }
        return d;
    }

    std::pair<unsigned int, prob_t> getTopNeighbors(
    vID_t v, prob_t tau, std::vector<bool> const &deleted)
    {
        assert(sortFlag == SortBy::Probability);
        auto lowProb = PROB1;
        auto d       = 0U;
        auto cur     = PROB1;
        for (auto &e : getEdgesOf(v))
        {
            if (deleted[e.v]) continue;
            cur *= e.p;
            if (cur < tau) break;
            lowProb = e.p;
            d++;
        }
        return {d, lowProb};
    }

    std::pair<unsigned int, prob_t> getTopTriangle(vID_t v, vID_t u, prob_t p,
    prob_t tau, std::vector<bool> const &vertRemoved) const;

    std::pair<unsigned int, prob_t> getTopTriangle(vID_t u, prob_t p,
    prob_t tau, unsigned int lb, std::vector<prob_t> const &vNeighbors) const;

    /**
     * @brief Reduce the graph to (top_k, tau)-core. The edges of the graph
     * need to be sorted in descending order of probability, and
     * topTauDegree must be computed first.
     *
     * @param k
     * @param tau
     * @return std::vector<int>
     */
    void toTopKTauCore(std::size_t k, prob_t tau);

    void toTopKTauCore_fast(std::size_t k)
    {
        std::vector<bool> remain(V, false);
        std::erase_if(vertices, [&](vID_t v) { return topCoreNumber[v] < k; });
        for (auto v : vertices) remain[v] = true;

        for (auto v : vertices)
        {
            auto b      = edges.begin() + begins[v];
            auto e      = b + degrees[v];
            auto newEnd = std::remove_if(
            b, e, [&remain](edgeEle const &e) { return !remain[e.v]; });
            degrees[v] = newEnd - b;
        }
    }

    /**
     * @brief
     *
     * @param k
     * @param tau
     * @param vertices
     * @return std::vector<vID_t> degeneracy order
     */
    std::vector<vID_t> topKCoreDecompose(
    unsigned int k, prob_t tau, std::vector<vID_t> &vertices);

    void colorize(std::vector<vID_t> const &order, unsigned int coreNum = 0U);

    void CTCP(unsigned int const k, prob_t const tau);

    void sortEdges(SortBy const _sortFlag)
    {
        if (_sortFlag == this->sortFlag) return;

        for (auto v : vertices)
        {
            auto b = edges.begin() + begins[v];
            auto e = b + degrees[v];
            if (_sortFlag == SortBy::VertexID)
                std::sort(b, e,
                [](edgeEle const &a, edgeEle const &b) { return a.v < b.v; });
            else
                std::sort(b, e,
                [](edgeEle const &a, edgeEle const &b) { return a.p > b.p; });
        }

        this->sortFlag = _sortFlag;
        return;
    }

private:
    void reBuild(std::vector<bool> const &vertRemoved);
};

UncertainGraph readFromFile(std::string_view filename);
void           saveToFile(UncertainGraph const &g, std::string_view filename);

class subUG
{
public:
    vID_t                V;
    std::vector<vID_t>   vertices;
    std::vector<prob_t>  maxProb;
    std::vector<edgeEle> edges;
    std::vector<size_t>  begins;
    std::vector<size_t>  degrees;
    std::vector<vID_t>   backward;

    std::vector<unsigned int> coreNum;
    std::vector<unsigned int> colorNum;
    std::vector<prob_t>       probCoff;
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
    explicit subUG(vID_t V, vID_t maximumV, std::vector<prob_t> &&probCoff) :
    V(V), probCoff(probCoff) /*, maximumV(maximumV)*/
    {
        vertices.reserve(V);
        // edges.resize(V);
        backward.reserve(V);
        coreNum.resize(V);
        colorNum.resize(V);
        buff.assign(V + 1, false); // 多留一个位置，由于标记不存在的点
        foreward
        = std::vector<vID_t>(maximumV, V); // 如果被映射为V，则该点不存在
    }

    unsigned int getSubGraph(vID_t v, UncertainGraph const &g, prob_t tau,
    unsigned int lb, std::vector<bool> const &visited);

    void toTopKTauCore_fast(std::size_t k)
    {
        std::vector<bool> deleted(V, true);
        std::erase_if(vertices, [&](vID_t v) { return coreNum[v] < k; });
        for (auto v : vertices) deleted[v] = false;
        for (auto v : vertices)
        {
            auto b      = edges.begin() + begins[v];
            auto e      = b + degrees[v];
            auto newEnd = std::remove_if(
            b, e, [&deleted](edgeEle const &e) { return deleted[e.v]; });
            degrees[v] = newEnd - b;
        }
        return;
    }

    auto getEdgesOf(vID_t v)
    {
        return std::span<edgeEle>(edges.begin() + begins[v], degrees[v]);
    }

    auto getEdgesOf(vID_t v) const
    {
        return std::span<edgeEle const>(edges.begin() + begins[v], degrees[v]);
    }

    auto getEdgesOf_it(vID_t v)
    {
        return edge_iterator(edges.begin() + begins[v], degrees[v]);
    }

    auto getEdgesOf_it(vID_t v) const
    {
        return edge_const_iterator(edges.begin() + begins[v], degrees[v]);
    }

private:
    std::vector<vID_t>  foreward;
    std::vector<prob_t> edgeStack;
    std::priority_queue<prob_t, std::vector<prob_t>, std::greater<prob_t>>
    topProb;
};

extern Timer EGOtime;
extern Timer getVerticesTime;
extern Timer copyEdgeTime;
extern Timer coPrueTime;
extern Timer UBTime;
extern Timer otherTime;

extern Timer CTCP_oppo;
extern Timer CTCP_vCal;
extern Timer CTCP_eCal;
extern Timer CTCP_chkE;
extern Timer CTCP_updv;
extern Timer CTCP_upde;
extern Timer CTCP_reBd;
extern Timer CTCP_topTri;
extern Timer CTCP_probTri;

struct FakeInfo
{
    unsigned int fakeDegree;
    prob_t       fakeProb;

    // #ifdef LOGPROB
    //     constexpr FakeInfo() :
    //     fakeDegree(0), fakeProb(-std::numeric_limits<double>::infinity())
    //     {
    //     }
    // #else
    //     constexpr FakeInfo() : fakeDegree(0), fakeProb(0.0) {}
    // #endif

    FakeInfo(decltype(fakeDegree) d, decltype(fakeProb) p) :
    fakeDegree(d), fakeProb(p)
    {
    }

    FakeInfo(std::pair<decltype(fakeDegree), decltype(fakeProb)> p) :
    fakeDegree(p.first), fakeProb(p.second)
    {
    }
};

} // namespace GraphNameSpace
