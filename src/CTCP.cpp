#include "UncertainGraph.hpp"
#include "utils.hpp"

#include <algorithm>
#include <unordered_map>
#include <tuple>
#include <cmath>
#include <cstdlib>

using namespace GraphNameSpace;

using std::queue;
using std::unordered_map;
using std::vector;

using std::sort;

// 如果是对数概率，那么概率比0大就是被删除
// 如果是原概率，那么概率比0小就是被删除

Timer GraphNameSpace::CTCP_oppo;
Timer GraphNameSpace::CTCP_vCal;
Timer GraphNameSpace::CTCP_eCal;
Timer GraphNameSpace::CTCP_chkE;
Timer GraphNameSpace::CTCP_updv;
Timer GraphNameSpace::CTCP_upde;
Timer GraphNameSpace::CTCP_reBd;
Timer GraphNameSpace::CTCP_topTri;
Timer GraphNameSpace::CTCP_probTri;

static inline void deleteEdge(vector<edgeEle>::iterator it) { it->p = -it->p; }

static inline bool isVaildEdge(vector<edgeEle>::const_iterator it)
{
#ifdef LOGPROB
    return std::signbit(it->p);
#else
    return !std::signbit(it->p);
#endif
}

static inline bool isVaildEdge(edgeEle e)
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
vID_t v, vID_t u, double p, double tau) const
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
            if (auto curProb = pbMulti(ut->p, vt->p); curProb >= tau)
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
        curProb = pbMulti(curProb, tri);
        if (curProb < tau) break;
        lowProb = tri;
        count++;
    }

    return {count, lowProb};
}

std::pair<unsigned int, double> UncertainGraph::getTopTriangle(vID_t v, vID_t u,
double p, double tau, unsigned int lb, vector<int> const &vNeighbors) const
{
    CTCP_topTri.start();
    assert(sortFlag == SortBy::VertexID);
#if LOGPROB
    tau -= p;
#else
    tau /= p;
#endif
    std::vector<double> triangles;

    for (auto e : getEdgesOf(u))
    {
        if (!isVaildEdge(e)) continue;
        if (vNeighbors[e.v] == -1) continue;
        auto f = *(edges.begin() + begins[v] + vNeighbors[e.v]);
        if (!isVaildEdge(f)) continue;

        if (auto p = pbMulti(e.p, f.p); p >= tau) triangles.push_back(p);
    }

    if (triangles.size() < lb)
        return {0, -std::numeric_limits<double>::infinity()};
    CTCP_probTri.start();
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
        curProb = pbMulti(curProb, tri);
        if (curProb < tau) break;
        lowProb = tri;
        count++;
    }

    CTCP_probTri.stop();
    CTCP_topTri.stop();
    return {count, lowProb};
}

void UncertainGraph::CTCP(unsigned int const cliqueBound, double const tau)
{
    assert(this->sortFlag == SortBy::VertexID);

    // 避免调用构造函数
    FakeInfo *fakeVert
    = static_cast<FakeInfo *>((malloc(sizeof(FakeInfo) * this->V)));
    FakeInfo *fakeEdge
    = static_cast<FakeInfo *>((malloc(sizeof(FakeInfo) * this->edges.size())));

    auto const coreBound  = cliqueBound - 1;
    auto const trussBound = cliqueBound - 2;

    queue<vID_t> queueVert;

    queue<std::pair<vID_t, size_t>> queueEdge;

    vector<bool> vertRemoved(this->V, true);
    // vector<bool> edgeInQueue(edges.size(), false);
    for (auto v : vertices) vertRemoved[v] = false;

    CTCP_oppo.start();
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
    CTCP_oppo.stop();

    CTCP_vCal.start();
    for (auto v : this->vertices)
        fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved, *this);
    CTCP_vCal.stop();

    auto updateVert = [&](vID_t v, double p)
    {
        if (vertRemoved[v]) return;
        if (fakeVert[v].fakeProb > p) return;
        fakeVert[v].fakeDegree--;
        if (fakeVert[v].fakeDegree >= coreBound) return;
        fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved, *this);
        if (fakeVert[v].fakeDegree < coreBound)
        {
            vertRemoved[v] = true;
            queueVert.push(v);
        }
    };

    /**
     * @brief 三角形uvw，边u,v被删除，要检查边v,w。
     *
     * @param it 边v,w
     * @param cur 边v,u
     * @param that 边u,w
     */
    auto checkEdge
    = [&](vID_t v, vector<edgeEle>::iterator it, vector<edgeEle>::iterator cur,
      vector<edgeEle>::iterator that) -> void
    {
        if (vertRemoved[v]) return;
        if (vertRemoved[it->v]) return;
        if (!isVaildEdge(it)) return;
        CTCP_chkE.start();
        // auto u = cur->v;
        auto w = it->v;
        // 保持 v 指向 w，则即 v<w
        if (w < v)
        {
            it = edges.begin() + opposite[it - edges.begin()];
            std::swap(v, w);
        }
        auto curOffset = it - edges.begin();
        if (pbMulti(getRealProb(cur->p), getRealProb(that->p))
            >= fakeEdge[curOffset].fakeProb)
        {
            auto &fakePos = fakeEdge[curOffset];
            if (fakePos.fakeDegree != 0) fakePos.fakeDegree--;
            if (fakePos.fakeDegree < trussBound)
                fakePos = getTopTriangle(v, w, it->p, tau);
            if (fakePos.fakeDegree < trussBound)
            {
                queueEdge.emplace(v, curOffset);
                auto jt = edges.begin() + opposite[it - edges.begin()];
                assert(isVaildEdge(jt));

                auto edgeProb = it->p;

                deleteEdge(it);
                deleteEdge(jt);

                updateVert(v, edgeProb);
                updateVert(w, edgeProb);
            }
        }
        CTCP_chkE.stop();
    };

    CTCP_eCal.start();
    vector<int> vNeighbors(V, -1);
    for (auto v : this->vertices)
    {
        if (vertRemoved[v]) continue;

        for (auto i = 0; auto e : getEdgesOf(v)) vNeighbors[e.v] = i++;

        auto b = edges.begin() + begins[v];
        auto e = b + degrees[v];
        for (; b != e; b++)
        {
            auto u = b->v;
            if (u < v) continue;
            if (vertRemoved[u]) continue;
            auto offset = b - edges.begin();
            fakeEdge[offset]
            = getTopTriangle(v, u, b->p, tau, trussBound, vNeighbors);
            if (fakeEdge[offset].fakeDegree < trussBound)
            {
                queueEdge.push({v, offset});
                deleteEdge(b);
                deleteEdge(edges.begin() + opposite[offset]);

                // TODO: 更新前面已计算的边

                updateVert(v, b->p);
                updateVert(u, b->p);
                if (vertRemoved[v]) break;
            }
        }

        for (auto e : getEdgesOf(v)) vNeighbors[e.v] = -1;
    }
    CTCP_eCal.stop();

    while (!queueVert.empty() && !queueEdge.empty())
    {
        CTCP_upde.start();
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
        CTCP_upde.stop();

        CTCP_updv.start();
        while (!queueVert.empty())
        {
            auto v = queueVert.front();
            queueVert.pop();
            // fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved,
            // *this); if (fakeVert[v].fakeDegree >= coreBound) continue;
            // vertRemoved[v] = true;
            assert(
            getTopNeighbors_vID(v, tau, vertRemoved, *this).first < coreBound);
            for (auto e : getEdgesOf(v)) updateVert(e.v, e.p);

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
        CTCP_updv.stop();
    }

    free(fakeVert);
    free(fakeEdge);

    reBuild(vertRemoved);
}

void UncertainGraph::reBuild(vector<bool> const &vertRemoved)
{
    CTCP_reBd.start();
    std::erase_if(vertices, [&](vID_t v) { return vertRemoved[v]; });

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
    CTCP_reBd.stop();
    return;
}
