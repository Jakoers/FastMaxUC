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

static inline bool isValidProb(prob_t p)
{
#if LOGPROB
    return std::signbit(p);
#else
    return !std::signbit(p);
#endif
}

static inline bool isValidEdge(vector<edgeEle>::const_iterator it)
{
    return isValidProb(it->p);
}

static inline bool isValidEdge(edgeEle e) { return isValidProb(e.p); }

static inline double getRealProb(prob_t p)
{
#ifdef LOGPROB
    return p > 0 ? -p : p;
#else
    return p < 0 ? -p : p;
#endif
}

std::pair<unsigned int, double> getTopNeighbors_vID(vID_t v, prob_t tau,
std::vector<bool> const &vertRemoved, UncertainGraph const &g)
{
    assert(g.sortFlag == UncertainGraph::SortBy::VertexID);
    double     lowProb = PROB1;
    auto const edges   = g.getEdgesOf(v);
    auto       orders  = argmax(edges, probGreater);
    auto       d       = 0U;
    auto       cur     = PROB1;
    for (auto i : orders)
    {
        auto e = edges[i];
        if (vertRemoved[e.v]) continue;
        if (!isValidEdge(e)) continue;
        cur = pbMul(cur, e.p);
        if (cur < tau) break;
        lowProb = e.p;
        d++;
    }
    return {d, lowProb};
}

std::pair<unsigned int, double> UncertainGraph::getTopTriangle(
vID_t v, vID_t u, double p, double tau, vector<bool> const &vertRemoved) const
{
    assert(sortFlag == SortBy::VertexID);
    tau = pbDiv(tau, p);
    std::vector<double> triangles;

    for (auto ut = getEdgesOf_it(u), vt = getEdgesOf_it(v); ut && vt;)
    {
        if (vertRemoved[ut->v] || !isValidEdge(ut) || (ut->v < vt->v)) ++ut;
        else if (vertRemoved[vt->v] || !isValidEdge(vt) || (ut->v > vt->v))
            ++vt;
        else
        {
            if (auto curProb = pbMul(ut->p, vt->p); curProb >= tau)
                triangles.push_back(curProb);
            ++ut;
            ++vt;
        }
    }

    sort(triangles.begin(), triangles.end(), std::greater());
    auto count   = 0U;
    auto lowProb = PROB0;
    auto curProb = PROB1;
    for (auto tri : triangles)
    {
        curProb = pbMul(curProb, tri);
        if (curProb < tau) break;
        lowProb = tri;
        count++;
    }

    return {count, lowProb};
}

/**
 * @brief 获取边(v,u)的top 三角形
 *
 * @param u
 * @param p
 * @param tau
 * @param lb
 * @param vNeighbors v的到其他点的边的概率，PROB0表示不存在
 * @return std::pair<unsigned int, double>
 */
std::pair<unsigned int, double> UncertainGraph::getTopTriangle(vID_t u,
double p, double tau, unsigned int lb, vector<prob_t> const &vNeighbors) const
{
    CTCP_topTri.start();
    assert(sortFlag == SortBy::VertexID);
    tau = pbDiv(tau, p);
    std::vector<double> triangles;

    for (auto e : getEdgesOf(u))
    {
        if (!isValidEdge(e)) continue;
        auto fp = vNeighbors[e.v];
        if (fp == PROB0) continue;
        if (auto q = pbMul(e.p, fp); q >= tau) triangles.push_back(q);
    }

    if (triangles.size() < lb)
    {
        CTCP_topTri.stop();
        return {0, PROB0};
    }
    CTCP_probTri.start();
    sort(triangles.begin(), triangles.end(), std::greater());
    unsigned int count = 0;
    double       lowProb{};
    auto         curProb = PROB1;
    for (auto tri : triangles)
    {
        curProb = pbMul(curProb, tri);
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

    queue<std::pair<vID_t, size_t>> queueEdge;

    vector<bool> vertRemoved(this->V, true);
    vector<bool> edgeRemoved(edges.size(), false); // 为true时边被删除并处理完成
    for (auto v : vertices) vertRemoved[v] = false;

    CTCP_oppo.start();

    // 希望边的数量不要超过unsigned int
    assert(edges.size() < std::numeric_limits<unsigned int>::max());
    vector<unsigned int> opposite(edges.size());

    {
        vector<unsigned int> curPos(V, 0U);
        for (auto v : vertices)
        {
            for (auto vt = getEdgesOf_it(v); vt; vt++)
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
                assert(curPos[u] < degrees[u]);
                opposite[vt - edges.begin()] = ut - edges.begin();
                opposite[ut - edges.begin()] = vt - edges.begin();
                curPos[u]++;
            }
        }
    }
    CTCP_oppo.stop();

    // 删除点w的所有边，按照需要更新所有id比w小的点
    auto const deleteVert_bound = [&](vID_t w)
    {
        auto const &f = [&](auto &&self, vID_t v, vID_t maxID) -> void
        {
            for (auto it = getEdgesOf_it(v); it; it++)
            {
                auto u = it->v;
                if (vertRemoved[u] || !isValidEdge(*it)) continue;
                // 保证每个计算过的点的度数合法
                assert(u > maxID || fakeVert[u].fakeDegree <= degrees[u]);
                auto jt       = edges.begin() + opposite[it - edges.begin()];
                auto tempProb = it->p;
                deleteEdge(it);
                deleteEdge(jt);
                if (u <= maxID)
                {
                    if (u < v) queueEdge.emplace(u, jt - edges.begin());
                    else queueEdge.emplace(v, it - edges.begin());
                    if (tempProb >= fakeVert[u].fakeProb)
                    {
                        fakeVert[u].fakeDegree--;
                        if (fakeVert[u].fakeDegree < coreBound)
                            fakeVert[u]
                            = getTopNeighbors_vID(u, tau, vertRemoved, *this);
                        if (fakeVert[u].fakeDegree < coreBound)
                        {
                            vertRemoved[u] = true;
                            self(self, u, maxID);
                        }
                    }
                }
            }
        };
        f(f, w, w);
    };

    CTCP_eCal.start();
    vector<prob_t> vNeighbors(V, PROB0);
    for (auto v : this->vertices)
    {
        fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved, *this);
        if (fakeVert[v].fakeDegree < coreBound)
        {
            vertRemoved[v] = true;
            deleteVert_bound(v);
            continue;
        }

        for (auto e : getEdgesOf(v))
        {
            if (!vertRemoved[e.v] && isValidEdge(e)) vNeighbors[e.v] = e.p;
        }

        for (auto it = getEdgesOf_it(v); it; it++)
        {
            auto u = it->v;
            if (vertRemoved[u] || u < v) continue;
            assert(isValidEdge(*it)); // 如果it无效，说明是之前删的，则有u<v
            auto offset = it - edges.begin();
            fakeEdge[offset]
            = getTopTriangle(u, it->p, tau, trussBound, vNeighbors);
            if (fakeEdge[offset].fakeDegree < trussBound)
            {
                queueEdge.emplace(v, offset);
                vNeighbors[u] = PROB0;

                auto edgeProb = it->p;

                deleteEdge(it);
                deleteEdge(edges.begin() + opposite[offset]);

                if (edgeProb >= fakeVert[v].fakeProb)
                {
                    fakeVert[v].fakeDegree--;
                    if (fakeVert[v].fakeDegree < coreBound)
                        fakeVert[v]
                        = getTopNeighbors_vID(v, tau, vertRemoved, *this);
                    if (fakeVert[v].fakeDegree < coreBound)
                    {
                        vertRemoved[v] = true;
                        deleteVert_bound(v);
                        break;
                    }
                }
            }
        }

        for (auto e : getEdgesOf(v)) vNeighbors[e.v] = PROB0;
    }
    CTCP_eCal.stop();

    auto const updateVert = [&](vID_t v, prob_t p)
    {
        auto const &f = [&](auto &&self, vID_t v, prob_t p) -> void
        {
            assert(isValidProb(p));
            if (vertRemoved[v]) return;
            assert(fakeVert[v].fakeDegree >= coreBound);
            if (fakeVert[v].fakeProb > p) return;
            fakeVert[v].fakeDegree--;
            if (fakeVert[v].fakeDegree < coreBound)
                fakeVert[v] = getTopNeighbors_vID(v, tau, vertRemoved, *this);
            if (fakeVert[v].fakeDegree >= coreBound) return;

            vertRemoved[v] = true;

            for (auto it = getEdgesOf_it(v); it; it++)
            {
                if (!isValidEdge(*it) || vertRemoved[it->v]) continue;
                auto offset_it = it - edges.begin();
                auto offset_jt = opposite[offset_it];
                auto jt        = edges.begin() + offset_jt;
                auto tempProb  = it->p;
                deleteEdge(it);
                deleteEdge(jt);
                if (it->v < v) queueEdge.emplace(it->v, offset_jt);
                else queueEdge.emplace(v, offset_it);
                self(self, it->v, tempProb);
            }
        };
        f(f, v, p);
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
        if (vertRemoved[v] || !isValidEdge(it)) return;
        CTCP_chkE.start();
        auto w         = it->v;
        auto curOffset = it - edges.begin();
        // 保持 v 指向 w
        if (v > w)
        {
            std::swap(v, w);
            curOffset = opposite[curOffset];
            it        = edges.begin() + curOffset;
        }
        assert(isValidEdge(it));

        if (pbMul(getRealProb(cur->p), getRealProb(that->p))
            >= fakeEdge[curOffset].fakeProb)
        {
            auto &fakePos = fakeEdge[curOffset];
            assert(fakePos.fakeDegree >= trussBound);
            fakePos.fakeDegree--;
            if (fakePos.fakeDegree < trussBound)
                fakePos = getTopTriangle(v, w, it->p, tau, vertRemoved);
            if (fakePos.fakeDegree < trussBound)
            {
                queueEdge.emplace(v, curOffset);
                auto jt = edges.begin() + opposite[curOffset];
                assert(isValidEdge(jt));

                auto edgeProb = it->p;

                deleteEdge(it);
                deleteEdge(jt);

                updateVert(v, edgeProb);
                updateVert(w, edgeProb);
            }
        }
        CTCP_chkE.stop();
    };

    CTCP_upde.start();
    while (!queueEdge.empty())
    {
        auto [v, offset] = queueEdge.front();
        queueEdge.pop();
        auto cur = edges.begin() + offset;
        auto u   = cur->v;
        assert(v < u);
        assert(!isValidEdge(cur));
        for (auto vt = getEdgesOf_it(v), ut = getEdgesOf_it(u); vt && ut;)
        {
            if (vt->v < ut->v || vertRemoved[vt->v]
                || edgeRemoved[vt - edges.begin()])
            {
                vt++;
                continue;
            }
            else if (vt->v > ut->v || vertRemoved[ut->v]
                     || edgeRemoved[ut - edges.begin()])
            {
                ut++;
                continue;
            }

            checkEdge(v, vt, cur, ut);
            checkEdge(u, ut, cur, vt);
            ut++;
            vt++;
        }
        edgeRemoved[offset]           = true;
        edgeRemoved[opposite[offset]] = true;
    }
    CTCP_upde.stop();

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
        auto tempBegin = curPos; // getEdgesOf需要原来的begins
        for (auto e : getEdgesOf(v))
        {
            if (vertRemoved[e.v]) continue;
            if (!isValidEdge(e)) continue;
            edges[curPos++] = e;
        }
        begins[v]  = tempBegin;
        degrees[v] = curPos - tempBegin;
    }

    edges.resize(curPos);
    CTCP_reBd.stop();
    return;
}
