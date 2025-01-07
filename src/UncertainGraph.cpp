#include "config.h"
#include "UncertainGraph.hpp"
#include "utils.hpp"

#include <stdio.h>
#include <iostream>

#include <tuple>
#include <cmath>

#include <algorithm>
#include <limits>

using namespace GraphNameSpace;

using std::cerr;
// using std::cout;
using std::endl;

using std::vector;

Timer GraphNameSpace::EGOtime;
Timer GraphNameSpace::getVerticesTime;
Timer GraphNameSpace::copyEdgeTime;
Timer GraphNameSpace::coPrueTime;
Timer GraphNameSpace::UBTime;
Timer GraphNameSpace::otherTime;

static inline double myFabs(double x) { return (x > 0) ? x : -x; }

UncertainGraph GraphNameSpace::readFromFile(std::string_view fileName)
{
    unsigned int            V;
    vector<vector<edgeEle>> edges;

    auto suffixBegin = fileName.find('.');
    if (fileName.substr(suffixBegin + 1) == "bin")
    {
        auto f = fopen(fileName.data(), "rb");
        if (f == NULL)
        {
            std::cerr << "Could not open file: " << fileName << std::endl;
            exit(1);
        }

        char        flag;
        std::size_t unusedVar;
        unusedVar = fread(&flag, sizeof(flag), 1, f);
#if LOGPROB
        if (flag == 'P')
        {
            cerr << "The program can only process logarithmic probabilities, "
                    "but the binary file stores the raw probabilities."
                 << endl;
            exit(1);
        }
#else
        if (flag == 'L')
        {
            cerr << "The program can only process raw probabilities, but the "
                    "binary file stores logarithmic probabilities."
                 << endl;
            exit(1);
        }
#endif
        unusedVar = fread(&V, sizeof(V), 1, f);
        edges.resize(V);
        vector<size_t> degree(V);
        unusedVar = fread(degree.data(), sizeof(degree[0]), V, f);

        for (auto i = 1U; i < V; i++)
        {
            edges[i].resize(degree[i]);
            unusedVar = fread(edges[i].data(), sizeof(edgeEle), degree[i], f);
        }

        unusedVar++;
        fclose(f);
    }
    else
    {
        auto f = fopen(fileName.data(), "r");
        if (f == NULL)
        {
            std::cerr << "Could not open file: " << fileName << std::endl;
            exit(1);
        }

        char  buffer[128];
        char *ptr;
        ptr = fgets(buffer, 128, f);
        if (ptr != buffer)
        {
            cerr << "error in readFromFile" << endl;
            exit(1);
        }
        int  maximumVertexID, E;
        auto readCount = sscanf(buffer, "%d %d", &maximumVertexID, &E);
        V              = maximumVertexID + 1;
        vector<int> degrees(V);
        // vector<vector<edgeEle>> edges(V);
        edges.resize(V);

        for (auto i = 0; i < E; i++)
        {
            int    u, v;
            double p;
            ptr = fgets(buffer, 128, f);
            if (ptr != buffer)
            {
                cerr << "error in readFromFile" << endl;
                exit(1);
            }
            sscanf(buffer, "%d %d %lf", &u, &v, &p);
            if (u == v) continue;
#if LOGPROB
            p = std::log(p);
#endif
            edges[u].emplace_back(v, p);
            edges[v].emplace_back(u, p);
            ++degrees[u];
            ++degrees[v];
        }
        fclose(f);

        for (auto &row : edges) { std::sort(row.begin(), row.end()); }
    }

    return UncertainGraph(V, std::move(edges));
}

void GraphNameSpace::saveToFile(
UncertainGraph const &g, std::string_view filename)
{
    auto f = fopen(filename.data(), "wb");
#if LOGPROB
    auto flag = 'L';
#else
    auto flag = 'P';
#endif
    fwrite(&flag, sizeof(flag), 1, f);
    fwrite(&(g.V), sizeof(g.V), 1, f);
    vector<size_t> degree(g.V);
    for (auto i = 1U; i < g.V; i++) degree[i] = g.edges[i].size();
    fwrite(degree.data(), sizeof(degree[0]), g.V, f);
    for (auto i = 1U; i < g.V; i++)
        fwrite(g.edges[i].data(), sizeof(edgeEle), degree[i], f);
    fclose(f);
    return;
}

// vector<edgeEle> UncertainGraph::getCommomNeighbors(vID_t u, vID_t v) const
// {
//     assert(this->sortFlag == UncertainGraph::SortBy::VertexID);
//     auto const &uNeibr = getVertexNeighbors(u);
//     auto const &vNeibr = getVertexNeighbors(v);

//     vector<edgeEle> commonNeighbours;
//     for (auto it = uNeibr.begin(), jt = vNeibr.begin();
//          it != uNeibr.end() && jt != vNeibr.end();)
//     {
//         auto un = it->v;
//         auto vn = jt->v;
//         if (un < vn) ++it;
//         else if (un > vn) ++jt;
//         else
//         {
//             if (auto up = it->p, vp = jt->p; up > 0 && vp > 0)
//                 commonNeighbours.emplace_back(un, up * vp);
//             ++it;
//             ++jt;
//         }
//     }

//     // std::sort(commonNeighbours.begin(), commonNeighbours.end());
//     return commonNeighbours;
// }

void UncertainGraph::toTopKTauCore(size_t k, double tau)
{
    vector<bool> deleted(V);

    for (auto v : vertices) deleted[v] = topTauDegree[v] < k;

    vector<int> deleteq;
    vector<int> deleteq2;
    for (auto v : vertices)
    {
        if (deleted[v]) continue;
        size_t d = getTopTauDegree(v, tau, deleted);
        if (d < k)
        {
            deleted[v] = true;
            deleteq.emplace_back(v);
        }
        else topTauDegree[v] = d;
    }

    while (!deleteq.empty())
    {
        for (auto v : deleteq)
        {
            for (auto e : edges[v])
            {
                if (deleted[e.v]) continue;

                size_t d = getTopTauDegree(e.v, tau, deleted);
                if (d < k)
                {
                    deleted[e.v] = true;
                    deleteq2.emplace_back(e.v);
                    // topTauDegree[e.v] = 0;
                }
                else topTauDegree[e.v] = d;
            }
        }
        deleteq.clear();
        std::swap(deleteq, deleteq2);
    }

    vector<vID_t> newVertices;
    newVertices.reserve(V);
    for (auto v : vertices)
    {
        if (!deleted[v]) newVertices.push_back(v);
    }
    induceByVertice(std::move(newVertices));
    return;
}

void UncertainGraph::toTopKTauCore_fast(std::size_t k)
{
    vector<vID_t> newV;
    std::copy_if(vertices.begin(), vertices.end(), std::back_inserter(newV),
    [&](auto v) { return topCoreNumber[v] >= k; });
    induceByVertice(std::move(newV));
    return;
}

/*
void UncertainGraph::toTopKtauTruss(size_t k, double tau)
{
    // positionIndex[v][i]表示edges[v的第i个邻居]中v的下标
    vector<vector<int>>  positionIndex(V);
    vector<unsigned int> curdegree(V, 0);

    // 所有边的共同邻居，按概率降序排序
    // cmnnbruv[u][i]是 u的第i条边的共同邻居
    // auto [x, y]:cmnnbruv[u][i]表示u的第x个邻居 和
    // u第i个邻居的第y个邻居是共同邻居
    vector<vector<vector<std::pair<int, int>>>> cmnnbruv(V);

    // auto t_prepare = clock();
    for (auto v : vertices)
    {
        positionIndex[v].reserve(edges[v].size());
        cmnnbruv[v].resize(edges[v].size());
        sort(edges[v].begin(), edges[v].end(),
             [](auto a, auto b) { return a.v < b.v; });
    }

    for (auto v : vertices)
    {
        for (auto [u, _] : edges[v])
        {
            if (u < v)
                continue;
            positionIndex[v].emplace_back(curdegree[u]++);
            positionIndex[u].emplace_back(curdegree[v]++);
        }
    }

    auto signEdge = [&](int v, int u, int index)
    {
        auto prob = -(edges[v][index].p);

        edges[v][index].p                   = prob;
        edges[u][positionIndex[v][index]].p = prob;
        curdegree[v]--;
        curdegree[u]--;
    };

    // stage I: 遍历所有点和边

    // auto                       t_stageI = clock();
    queue<std::pair<vID_t, int>> que;
    vector<edgeEle>              cn; // common neighbors

    struct cnIndex
    {
        int    index1;
        int    index2;
        double prob;
    };

    vector<cnIndex> cnindex;

    auto topTauProduct = [](vector<cnIndex> &cnindex, double p,
                            double tau) -> unsigned int
    {
        unsigned int count = 0;
        for (auto [_1, _2, prob] : cnindex)
        {
            p *= prob;
            if (p < tau)
                break;
            count++;
        }
        return count;
    };

    vector<int> vnVec(V); // 顶点的边的缓存，加快查询速度

    for (auto v : vertices)
    {
        std::fill(vnVec.begin(), vnVec.end(), -1);
        auto maxNeighbour = edges[v].back().v;
        for (size_t i = 0; i < edges[v].size(); ++i)
        {
            auto [u, p] = edges[v][i];
            if (p > 0)
                vnVec[u] = i;
        }

        for (size_t i = 0; i < edges[v].size(); ++i)
        {
            auto [u, p] = edges[v][i];
            if (u < v)
                continue;
            if (curdegree[v] < k || curdegree[u] < k)
            {
                que.emplace(v, i);
                signEdge(v, u, i);
                vnVec[u] = -1;
                continue;
            }

            cnindex.clear();
            // for (auto [w, q] : edges[u])
            for (size_t j = 0; j < edges[u].size(); ++j)
            {
                auto [w, q] = edges[u][j];
                if (w > maxNeighbour)
                    break;
                if (vnVec[w] == -1 || q < 0)
                    continue;
                if (auto prob = q * edges[v][vnVec[w]].p; prob > tau)
                {
                    cnindex.emplace_back(vnVec[w], j, prob);
                }
            }

            if (cnindex.size() < k)
            {
                que.emplace(v, i);
                signEdge(v, u, i);
                vnVec[u] = -1;
            }
            else
            {
                sort(cnindex.begin(), cnindex.end(),
                     [](auto a, auto b) { return a.prob > b.prob; });

                for (auto [ci, cj, _] : cnindex)
                {
                    cmnnbruv[v][i].emplace_back(ci, cj);
                }
                if (topTauProduct(cnindex, p, tau) < k)
                {
                    que.emplace(v, i);
                    signEdge(v, u, i);
                    vnVec[u] = -1;
                }
            }
        }
    }

    // auto t_stageII = clock();
    while (!que.empty())
    {
        auto [x, yindex] = que.front();
        auto y           = edges[x][yindex].v;
        que.pop();

        for (auto [xi, yi] : cmnnbruv[x][yindex])
        {
            // 检查边(x, u)的共同邻居数
            if (edges[x][xi].p > 0)
            {
                auto u = edges[x][xi].v;
                int  a, b, aindex;
                if (x < u)
                {
                    a      = x;
                    b      = u;
                    aindex = xi;
                }
                else
                {
                    a      = u;
                    b      = x;
                    aindex = positionIndex[x][xi];
                }
                cnindex.clear();
                if (curdegree[a] >= k && curdegree[b] >= k)
                {
                    for (auto [ai, bi] : cmnnbruv[a][aindex])
                    {
                        if (auto pa = edges[a][ai].p, pb = edges[b][bi].p;
                            pa > 0 && pb > 0 && pa * pb > tau)
                            cnindex.emplace_back(ai, bi, pa * pb);
                    }
                }

                if (cnindex.size() < k)
                {
                    que.emplace(a, aindex);
                    signEdge(a, b, aindex);
                }
                else
                {
                    cmnnbruv[a][aindex].clear();
                    if (topTauProduct(cnindex, edges[x][xi].p, tau) < k)
                    {
                        que.emplace(a, aindex);
                        signEdge(a, b, aindex);
                    }
                    else
                    {
                        for (auto [ai, bi, _] : cnindex)
                            cmnnbruv[a][aindex].emplace_back(ai, bi);
                    }
                }
            }

            // 检查边(y, v)的共同邻居数
            if (edges[y][yi].p > 0)
            {
                auto v = edges[y][yi].v;
                int  a, b, aindex;
                if (y < v)
                {
                    a      = y;
                    b      = v;
                    aindex = yi;
                }
                else
                {
                    a      = v;
                    b      = y;
                    aindex = positionIndex[y][yi];
                }
                cnindex.clear();
                if (curdegree[a] >= k && curdegree[b] >= k)
                {
                    for (auto [ai, bi] : cmnnbruv[a][aindex])
                    {
                        if (auto pa = edges[a][ai].p, pb = edges[b][bi].p;
                            pa > 0 && pb > 0 && pa * pb > tau)
                            cnindex.emplace_back(ai, bi, pa * pb);
                    }
                }

                if (cnindex.size() < k)
                {
                    que.emplace(a, aindex);
                    signEdge(a, b, aindex);
                }
                else
                {
                    cmnnbruv[a][aindex].clear();
                    if (topTauProduct(cnindex, edges[y][yi].p, tau) < k)
                    {
                        que.emplace(a, aindex);
                        signEdge(a, b, aindex);
                    }
                    else
                    {
                        for (auto [ai, bi, _] : cnindex)
                            cmnnbruv[a][aindex].emplace_back(ai, bi);
                    }
                }
            }
        }

        // auto        t_induce = clock();
        vector<vID_t> newVertices;

        // TODO：有些点的度数要求不够，但是它还有些边存在
        for (auto v : vertices)
        {
            if (curdegree[v] < k + 1)
                continue;
            sort(edges[v].begin(), edges[v].end());
            int d = 0;
            for (auto &e : edges[v])
            {
                if (e.p > 0)
                    edges[v][d++] = std::move(e);
                else
                    break;
            }
            edges[v].resize(d);
            newVertices.emplace_back(v);
        }
        this->vertices = std::move(newVertices);

        // auto t_end = clock();
        // cout << "prepare time: " << std::scientific
        //      << static_cast<double>((t_stageI - t_prepare)) / CLOCKS_PER_SEC
        //      << "\n";
        // cout << "stageI time: " << std::scientific
        //      << static_cast<double>((t_stageII - t_stageI)) / CLOCKS_PER_SEC
        //      << "\n";
        // cout << "stageII time: " << std::scientific
        //      << static_cast<double>((t_induce - t_stageII)) / CLOCKS_PER_SEC
        //      << "\n";
        // cout << "induce time: " << std::scientific
        //      << static_cast<double>((t_end - t_induce)) / CLOCKS_PER_SEC
        //      << "\n";
        return;
    }
}
*/

struct LayerHeap
{
    LayerHeap(int V, size_t maxDegree)
    {
        layers.resize(maxDegree + 1);
        position.resize(V);
    }

    void insert(vID_t v, unsigned int layer)
    {
        assert(layer < layers.size());
        position[v] = layers[layer].size();
        layers[layer].emplace_back(v, false);
    }

    std::pair<vID_t, bool> get(int layer) { return layers[layer].back(); }

    void pop(int layer) { layers[layer].pop_back(); }

    void move(vID_t v, bool fake, int from, int to)
    {
        auto w                    = layers[from].back();
        layers[from][position[v]] = w;
        position[w.first]         = position[v];
        layers[from].pop_back();

        position[v] = layers[to].size();
        layers[to].emplace_back(v, fake);
        return;
    }

    vector<int>                            position;
    vector<vector<std::pair<vID_t, bool>>> layers;
};

vector<vID_t> UncertainGraph::topKCoreDecompose(
unsigned int k, double tau, vector<vID_t> &vertices)
{
    vector<unsigned int> fakeDegree(V);
    vector<double>       fakeProb(V);
    vector<bool>         deleted(V, true);
    topCoreNumber = vector<unsigned int>(V);

    auto maxDegree = 0U;
    for (auto v : vertices) deleted[v] = false;
    for (auto v : vertices)
    {
        std::tie(fakeDegree[v], fakeProb[v]) = getTopNeighbors(v, tau, deleted);
        maxDegree = std::max(maxDegree, fakeDegree[v]);
    }

    LayerHeap lHeap(V, maxDegree);
    for (auto v : vertices) lHeap.insert(v, fakeDegree[v]);

    vector<vID_t> degeneracyOrder;
    degeneracyOrder.reserve(vertices.size());

    for (size_t coreNum = k; coreNum <= maxDegree; ++coreNum)
    {
        if (lHeap.layers[coreNum].empty()) continue;
        this->maxCoreNumber = coreNum;
        // while (!lHeap.layers[coreNum].empty())
        for (auto i = 0U; i < lHeap.layers[coreNum].size(); ++i)
        {
            auto [v, fake] = lHeap.layers[coreNum][i];
            // lHeap.pop(coreNum);
            if (fake)
            {
                auto [fd, fp] = getTopNeighbors(v, tau, deleted);
                if (fd > coreNum)
                {
                    lHeap.insert(v, fd);
                    fakeDegree[v] = fd;
                    fakeProb[v]   = fp;
                    continue;
                }
            }

            degeneracyOrder.emplace_back(v);
            topCoreNumber[v] = coreNum;
            deleted[v]        = true;

            for (auto [u, p] : getVertexNeighbors(v))
            {
                if (deleted[u]) continue;
                if (fakeDegree[u] > coreNum && p >= fakeProb[u])
                {
                    lHeap.move(u, true, fakeDegree[u], fakeDegree[u] - 1);
                    fakeDegree[u]--;
                }
            }
        }
    }
    return degeneracyOrder;
}

/*
vector<vID_t> UncertainGraph::topKCoreDecompose(
unsigned int k, double tau, vector<vID_t> &vertices)
{
    auto tempDegree = topTauDegree;
    auto maxDegree  = *std::max_element(tempDegree.begin(), tempDegree.end());

    vector<unsigned int>         position(V);
    vector<vector<unsigned int>> decomposeOrder(maxDegree + 1);
    vector<bool>                 deleted(V, true);
    topCoreNumber = vector<unsigned int>(V);

    for (auto v : vertices)
    {
        auto d      = tempDegree[v];
        position[v] = decomposeOrder[d].size();
        decomposeOrder[d].emplace_back(v);
        deleted[v] = false;
    }

    vector<vID_t> degeneracyOrder;
    degeneracyOrder.reserve(vertices.size());

    for (unsigned int coreNum = k; coreNum <= maxDegree; ++coreNum)
    {
        if (decomposeOrder[coreNum].empty()) continue;
        this->maxCoreNumber = coreNum;
        for (size_t i = 0; i != decomposeOrder[coreNum].size(); ++i)
        {
            auto v = decomposeOrder[coreNum][i];
            // decomposeOrder[coreNum].pop_back();
            degeneracyOrder.emplace_back(v);
            topCoreNumber[v] = coreNum;
            deleted[v]        = true;

            for (auto [u, _] : getVertexNeighbors(v))
            {
                if (deleted[u]) continue;
                auto newdegree
                = std::max(coreNum, getTopTauDegree(u, tau, deleted));
                auto &d = tempDegree[u];
                if (newdegree != d)
                {
                    auto w                         = decomposeOrder[d].back();
                    position[w]                    = position[u];
                    decomposeOrder[d][position[u]] = w;
                    decomposeOrder[d].pop_back();
                    position[u] = decomposeOrder[newdegree].size();
                    decomposeOrder[newdegree].emplace_back(u);
                    d = newdegree;
                }
            }
        }
    }
    return degeneracyOrder;
}
*/
void UncertainGraph::colorize(
std::vector<vID_t> const &order, unsigned int coreNum)
{
    color                 = vector<unsigned int>(V, 0);
    auto         maxColor = topCoreNumber[order.back()] + 1;
    vector<bool> colorCount(maxColor + 1, false);
    for (auto it = order.rbegin(); it != order.rend(); ++it)
    {
        int v = *it;

        // 所有的函数调用都传的degeneracy order
        // if (topCoreNumber[v] < coreNum) continue;
        if (topCoreNumber[v] < coreNum) break;
        for (auto [u, _] : getVertexNeighbors(v)) colorCount[color[u]] = true;
        for (unsigned int c = 1U; c <= maxColor; ++c)
        {
            if (!colorCount[c])
            {
                color[v] = c;
                break;
            }
        }
        if (color[v] == 0)
        {
            color[v] = ++maxColor;
            colorCount.push_back(false);
        }
        std::fill(colorCount.begin(), colorCount.end(), false);

    }
    this->maxColor = maxColor;
    return;
}

void UncertainGraph::toDAG(vector<int> const &order)
{
    vector<bool> deleted(V, false);
    for (auto v : order)
    {
        deleted[v] = true;
        for (auto it = edges[v].begin(); it != edges[v].end(); it++)
        {
            if (deleted[it->v]) deleteEdge(v, it);
        }
    }
}

unsigned int subUG::getSubGraph(vID_t v, UncertainGraph const &g, double tau,
unsigned int lb, std::vector<bool> const &visited)
{
    EGOtime.start();

    getVerticesTime.start();
    maxProb.clear();
    backward.clear();
    // foreward[v] = 0; //! 防止出现重复的跟0相关的边，v不放入foreward
    backward.push_back(v);
    edges[0].clear();
    buff[0] = true;
    for (auto [u, p] : g.edges[v])
    {
        if (visited[u]) continue;
        vID_t u0    = backward.size();
        foreward[u] = u0;
        buff[u0]    = true;
        backward.push_back(u);
        edges[u0].clear();
        edges[u0].emplace_back(0, p);
        edges[0].emplace_back(u0, p);
    }

    vertices.resize(backward.size());
    std::iota(vertices.begin(), vertices.end(), 0U);
    getVerticesTime.stop();

    copyEdgeTime.start();
    bool changed = false;
    for (auto u0 = 1U; u0 < backward.size(); u0++)
    {
        auto u = backward[u0];
        for (auto [w, p] : g.edges[u])
        {
            assert(foreward[w] <= V);
            if (auto w0 = foreward[w]; buff[w0])
            {
                edges[u0].emplace_back(w0, p);
            }
        }
        if (edges[u0].size() < lb - 1)
        {
            changed  = true;
            buff[u0] = false;
        }
    }

    for (auto u : backward) foreward[u] = V;
    copyEdgeTime.stop();

    coPrueTime.start();
    while (changed)
    {
        changed = false;
        std::erase_if(vertices, [&](vID_t v) { return !buff[v]; });
        for (auto u0 : vertices)
        {
            std::erase_if(edges[u0], [&](edgeEle e) { return !buff[e.v]; });
            if (edges[u0].size() < lb - 1)
            {
                changed  = true;
                buff[u0] = false;
            }
        }
    }

    for (auto v : vertices) buff[v] = false;
    coPrueTime.stop();

    UBTime.start();
    maxProb.assign(backward.size(), -std::numeric_limits<double>::max());
    auto edgeSizeBound = g.maxCoreNumber * (g.maxCoreNumber + 1) / 2;
    for (auto w : vertices)
    {
        for (auto [u, p] : edges[w])
        {
            if (u > w) break;
            if (topProb.size() < edgeSizeBound) topProb.push(p);
            else if (topProb.top() < p) { topProb.pop(), topProb.push(p); }
            maxProb[w] = std::max(maxProb[w], p);
            maxProb[u] = std::max(maxProb[u], p);
        }
    }
    unsigned int upperBound
    = std::floor((1 + std::sqrt(1 + 8 * topProb.size())) / 2);
    edgeStack.reserve(topProb.size());
    while (!topProb.empty())
    {
        edgeStack.push_back(topProb.top());
        topProb.pop();
    }
#if LOGPROB
    auto curProb = 0.0;
#else
    auto curProb = 1.0;
#endif
    for (unsigned int i = 2; i <= upperBound; ++i)
    {
        for (unsigned int j = 1; j < i; ++j)
        {
#if LOGPROB
            curProb += edgeStack.back();
#else
            curProb *= edgeStack.back();
#endif
            edgeStack.pop_back();
        }
        probCoff[i] = curProb;
        if (curProb < tau) upperBound = i - 1;
    }
    edgeStack.clear();
    UBTime.stop();

    otherTime.start();
    maxColor = 0;
    for (auto w : vertices)
    {
        coreNum[w]  = g.topCoreNumber[backward[w]];
        colorNum[w] = g.color[backward[w]];
        maxColor    = std::max(maxColor, colorNum[w]);
    }
    otherTime.stop();

    // sortTime.start();
    // for (auto &edge : edges)
    // {
    //     sort(edge.begin(), edge.end(),
    //     [&](edgeEle a, edgeEle b) { return (a.v < b.v); });
    // }

    // for (auto &edge : edges)
    // {
    //     sort(edge.begin(), edge.end(), [&](edgeEle a, edgeEle b)
    //     {
    //         return (edges[a.v].size() > edges[b.v].size())
    //             || (edges[a.v].size() == edges[b.v].size() && a.v < b.v);
    //     });
    // }
    // sortTime.stop();

    EGOtime.stop();
    return upperBound;
}
