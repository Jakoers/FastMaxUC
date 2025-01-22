#include "UncertainGraph.hpp"
#include "utils.hpp"

#include <algorithm>
#include <unordered_map>
#include <tuple>
#include <cmath>

using namespace GraphNameSpace;

using std::queue;
using std::unordered_map;
using std::vector;

using std::sort;

#include <iostream>

#define ASSERT_WITH_VALUE(condition, it)                                      \
    do {                                                                      \
        if (!(condition))                                                     \
        {                                                                     \
            std::cerr << "Assertion failed: " #condition ", value: " << it->p \
                      << std::endl;                                           \
            std::abort();                                                     \
        }                                                                     \
    } while (false)

// 如果是对数概率，那么概率比0大就是被删除
// 如果是原概率，那么概率比0小就是被删除

static inline void deleteEdge(vector<edgeEle>::iterator it) { it->p = -it->p; }

static inline bool isVaildEdge(vector<edgeEle>::const_iterator const &it)
{
#ifdef LOGPROB
    return std::signbit(it->p);
#else
    return !std::signbit(it->p);
#endif
}

static inline bool isVaildEdge(edgeEle const &e)
{
#ifdef LOGPROB
    return std::signbit(e.p);
#else
    return !std::signbit(e.p);
#endif
}

static inline double getRealProb(double p)
{
#ifdef LOGPROB
    return p > 0 ? -p : p;
#else
    return p < 0 ? -p : p;
#endif
}

std::pair<unsigned int, double> getTopNeighbors_vID(
vID_t v, double tau, std::vector<bool> const &deleted, UncertainGraph const &g)
{
    assert(g.sortFlag == UncertainGraph::SortBy::VertexID);
    double     lowProb = std::numeric_limits<double>::infinity();
    auto const edges   = g.getEdgesOf(v);
    auto       orders  = argmax(edges, probGreater);
    auto       d       = 0U;
#ifdef LOGPROB
    double cur = 0.0;
#else
    double cur = 1.0;
#endif
    for (auto i : orders)
    {
        auto e = edges[i];
        if (!isVaildEdge(e)) continue;
        if (deleted[e.v]) continue;
#ifdef LOGPROB
        cur += e.p;
#else
        cur *= e.p;
#endif
        // cur = pbMulti(cur,e.p);
        if (cur < tau) break;
        lowProb = e.p;
        d++;
    }
    return {d, lowProb};
}

std::pair<unsigned int, double> UncertainGraph::getTopTriangle(
vID_t u, vID_t v, double p, double tau) const
{
    assert(sortFlag == SortBy::VertexID);
#if LOGPROB
    tau -= p;
#else
    tau /= p;
#endif
    std::vector<double> triangles;

    auto ut   = edges.begin() + begins[u];
    auto vt   = edges.begin() + begins[v];
    auto uend = ut + degrees[u];
    auto vend = vt + degrees[v];
    while (ut != uend && vt != vend)
    {
        if (!isVaildEdge(ut) || (ut->v < vt->v)) ++ut;
        else if (!isVaildEdge(vt) || (ut->v > vt->v)) ++vt;
        else
        {
#if LOGPROB
            if (auto curProb = ut->p + vt->p; curProb >= tau)
#else
            if (auto curProb = ut->p * vt->p; curProb >= tau)
#endif
                triangles.push_back(curProb);
            ++ut;
            ++vt;
        }
    }

    sort(triangles.begin(), triangles.end(), std::greater());
    unsigned int count   = 0;
    double       lowProb = std::numeric_limits<double>::infinity();
#if LOGPROB
    auto curProb = 0.0;
#else
    auto curProb = 1.0;
#endif
    for (auto tri : triangles)
    {
#if LOGPROB
        curProb += tri;
#else
        curProb *= tri;
#endif
        if (curProb < tau) break;
        lowProb = tri;
        count++;
    }

    return {count, lowProb};
}

void UncertainGraph::CTCP(unsigned int const cliqueBound, double const tau)
{
    assert(this->sortFlag == SortBy::VertexID);
    vector<FakeInfo> fakeVert(this->V);
    vector<FakeInfo> fakeEdge(this->edges.size());

    auto const coreBound  = cliqueBound - 1;
    auto const trussBound = cliqueBound - 2;

    queue<vID_t> queueVert;

    queue<std::pair<vID_t, size_t>> queueEdge;

    vector<bool> vertRemoved(this->V, true);
    // vector<bool> edgeInQueue(edges.size(), false);
    for (auto v : vertices) vertRemoved[v] = false;

    assert(edges.size() < std::numeric_limits<unsigned int>::max());
    vector<unsigned int> opposite(edges.size());
    {
        vector<unsigned int> curPos(V, 0U);
        for (auto v : vertices)
        {
            auto vt = edges.begin() + begins[v];
            auto ve = vt + degrees[v];
            for (; vt != ve; vt++)
            {
                auto u = vt->v;
                if (u > v) break; // (1,2)的pos由(2,1)设定
                if (vertRemoved[u]) continue;

                auto ut = edges.begin() + begins[u] + curPos[u];
                while (ut->v != v)
                {
                    curPos[u]++;
                    ut++;
                }
                opposite[vt - edges.begin()] = ut - edges.begin();
                opposite[ut - edges.begin()] = vt - edges.begin();
                curPos[u]++;
            }
        }
    }

    for (auto v : this->vertices)
        fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved, *this);

    for (auto v : this->vertices)
    {
        if (fakeVert[v].fakeDegree < coreBound) continue;
        auto b = edges.begin() + begins[v];
        auto e = b + degrees[v];
        for (; b != e; b++)
        {
            // auto &cur = *b;
            auto u = b->v;
            if (u < v) continue;
            auto offset      = b - edges.begin();
            fakeEdge[offset] = getTopTriangle(v, u, b->p, tau);
            if (fakeEdge[offset].fakeDegree < trussBound)
            {
                queueEdge.push({v, offset});
                deleteEdge(b);
                deleteEdge(edges.begin() + opposite[offset]);

                if (auto [d, p] = fakeVert[v]; p <= b->p && d >= coreBound)
                {
                    fakeVert[v].fakeDegree--;
                    if (fakeVert[v].fakeDegree < coreBound)
                        fakeVert[v]
                        = getTopNeighbors_vID(v, tau, vertRemoved, *this);
                    if (fakeVert[v].fakeDegree < coreBound)
                    {
                        vertRemoved[v] = true;
                        queueVert.push(v);
                    }
                }
                if (auto [d, p] = fakeVert[u]; p <= b->p && d >= coreBound)
                {
                    fakeVert[u].fakeDegree--;
                    if (fakeVert[u].fakeDegree < coreBound)
                        fakeVert[u]
                        = getTopNeighbors_vID(u, tau, vertRemoved, *this);
                    if (fakeVert[u].fakeDegree < coreBound)
                    {
                        vertRemoved[u] = true;
                        queueVert.push(u);
                    }
                }
            }
        }
    }

    auto checkEdge
    = [&](vID_t v, vector<edgeEle>::iterator it, vector<edgeEle>::iterator cur,
      vector<edgeEle>::iterator that) -> void
    {
        if (!isVaildEdge(it)) return;
        auto u = it->v;
        // 保持 v 指向 u，则即 v<u
        if (u < v)
        {
            it = edges.begin() + opposite[it - edges.begin()];
            std::swap(v, u);
        }
        auto curOffset = it - edges.begin();
        if (pbMulti(getRealProb(cur->p), getRealProb(that->p))
            >= fakeEdge[curOffset].fakeProb)
        {
            auto &fakePos = fakeEdge[curOffset];
            if (fakePos.fakeDegree != 0) fakePos.fakeDegree--;
            if (fakePos.fakeDegree < trussBound)
                fakePos = getTopTriangle(v, u, it->p, tau);
            if (fakePos.fakeDegree < trussBound)
            {
                queueEdge.emplace(v, curOffset);
                auto jt = edges.begin() + opposite[it - edges.begin()];
                assert(isVaildEdge(it));
                assert(isVaildEdge(jt));

                auto edgeProb = it->p;

                // TODO: 更新顶点伪度数！
                deleteEdge(it);
                deleteEdge(jt);

                if (auto [d, p] = fakeVert[v]; d >= coreBound && p <= edgeProb)
                {
                    fakeVert[v].fakeDegree--;
                    if (fakeVert[v].fakeDegree < coreBound)
                        fakeVert[v]
                        = getTopNeighbors_vID(v, tau, vertRemoved, *this);
                    if (fakeVert[v].fakeDegree < coreBound)
                    {
                        vertRemoved[v] = true;
                        queueVert.push(v);
                    }
                }
                if (auto [d, p] = fakeVert[u]; d >= coreBound && p <= edgeProb)
                {
                    fakeVert[u].fakeDegree--;
                    if (fakeVert[u].fakeDegree < coreBound)
                        fakeVert[u]
                        = getTopNeighbors_vID(u, tau, vertRemoved, *this);
                    if (fakeVert[u].fakeDegree < coreBound)
                    {
                        vertRemoved[u] = true;
                        queueVert.push(u);
                    }
                }

                assert(!isVaildEdge(it));
                assert(!isVaildEdge(jt));
            }
        }
    };

    while (!queueVert.empty() && !queueEdge.empty())
    {
        while (!queueEdge.empty())
        {
            auto [v, offset] = queueEdge.front();
            queueEdge.pop();
            auto &cur  = edges[offset];
            auto  u    = cur.v;
            auto  vt   = edges.begin() + begins[v];
            auto  vend = vt + degrees[v];
            auto  ut   = edges.begin() + begins[u];
            auto  uend = ut + degrees[u];
            while (vt != vend && ut != uend)
            {
                if (vt->v < ut->v || vertRemoved[vt->v])
                {
                    vt++;
                    continue;
                }
                else if (vt->v > ut->v || vertRemoved[ut->v])
                {
                    ut++;
                    continue;
                }

                checkEdge(v, vt, edges.begin() + offset, ut);
                checkEdge(u, ut, edges.begin() + offset, vt);
                ut++;
                vt++;
            }
        }

        while (!queueVert.empty())
        {
            auto v = queueVert.front();
            queueVert.pop();
            // fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved, *this);
            // if (fakeVert[v].fakeDegree >= coreBound) continue;
            // vertRemoved[v] = true;
            assert(
            getTopNeighbors_vID(v, tau, vertRemoved, *this).first < coreBound);
            for (auto e : getEdgesOf(v))
            {
                if (vertRemoved[e.v]) continue;
                // if (fakeVert[e.v].fakeDegree < coreBound) continue;
                if (fakeVert[e.v].fakeProb <= e.p)
                {
                    fakeVert[e.v].fakeDegree--;
                    if (fakeVert[e.v].fakeDegree < coreBound)
                        fakeVert[e.v]
                        = getTopNeighbors_vID(e.v, tau, vertRemoved, *this);
                    if (fakeVert[e.v].fakeDegree < coreBound)
                    {
                        vertRemoved[e.v] = true;
                        queueVert.push(e.v);
                    }
                }
            }

            auto vb = edges.begin() + begins[v];
            auto ve = vb + degrees[v];
            for (auto cur = vb; cur != ve; cur++)
            {
                auto vt = cur + 1;
                auto u  = cur->v;
                auto ut = edges.begin() + begins[u];
                auto ue = ut + degrees[u];
                while (vt != ve && ut != ue)
                {
                    if (vt->v < ut->v || vertRemoved[vt->v])
                    {
                        vt++;
                        continue;
                    }
                    else if (vt->v > ut->v || vertRemoved[ut->v])
                    {
                        ut++;
                        continue;
                    }

                    checkEdge(u, ut, cur, vt);
                    ut++;
                    vt++;
                }
            }
        }
    }

    reBuild(vertRemoved);
}

void UncertainGraph::reBuild(vector<bool> const &vertRemoved)
{
    std::erase_if(vertices, [&](vID_t v) { return vertRemoved[v]; });
    // assert(std::find(vertices.begin(), vertices.end(), 4328) ==
    // vertices.end());

    unsigned int curPos = 0;
    for (vID_t v = 0; v < V; v++)
    {
        if (vertRemoved[v])
        {
            begins[v]  = curPos;
            degrees[v] = 0;
            continue;
        }
        auto tempBegin = curPos;
        for (auto e : getEdgesOf(v))
        {
            if (vertRemoved[e.v]) continue;
            if (!isVaildEdge(e)) continue;
            edges[curPos++] = e;
        }
        begins[v]  = tempBegin;
        degrees[v] = curPos - tempBegin;
    }

    edges.resize(curPos);
    return;
}
