#include "UncertainGraph.hpp"
#include "prob.hpp"
#include "utils.hpp"

#include <cstdio>
#include <cstdlib>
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

/**
 * @brief Read the uncertain graph from file.
 *
 * NOTE: Theoretically, it can support vertices numbered 0. However, because the
 * heuristic effect is not good after adding the vertex numbered 0, it does not
 * support reading the existing vertex numbered 0.
 *
 * @param fileName
 * @return UncertainGraph
 */
UncertainGraph GraphNameSpace::readFromFile(std::string_view fileName)
{
    UncertainGraph g;

    unsigned int E;

    auto &V       = g.V;
    auto &begins  = g.begins;
    auto &degrees = g.degrees;
    auto &edges   = g.edges;

    std::size_t readCount;
    if (auto ext = fileName.find_last_of('.'); ext == std::string::npos)
    {
        std::cerr
            << "Unable to determine data type: missing filename extension in \""
            << fileName << "\"" << std::endl;
        exit(1);
    }
    else if (fileName.substr(ext + 1) == "bin")
    {
        auto f = fopen(fileName.data(), "rb");
        if (f == NULL)
        {
            std::cerr << "Could not open file: " << fileName << std::endl;
            exit(1);
        }

        char flag;
        readCount = fread(&flag, sizeof(flag), 1, f);
        if (readCount == 0)
        {
            std::cerr << "File format error: " << fileName << std::endl;
            exit(1);
        }
#if LOGPROB
        if (flag == 'P')
        {
            cerr
                << "The program can only process logarithmic probabilities, " "but the binary file stores the raw probabilities."
                << endl;
            exit(1);
        }
#else
        if (flag == 'L')
        {
            cerr
                << "The program can only process raw probabilities, but the " "binary file stores logarithmic probabilities."
                << endl;
            exit(1);
        }
#endif
        readCount = fread(&V, sizeof(V), 1, f);
        if (readCount == 0)
        {
            std::cerr << "File format error: " << fileName << std::endl;
            exit(1);
        }
        g.vertices.resize(V - 1);
        std::iota(g.vertices.begin(), g.vertices.end(), 1U);
        begins.resize(V);
        degrees.resize(V);
        readCount = fread(&E, sizeof(E), 1, f);
        if (readCount == 0)
        {
            std::cerr << "File format error: " << fileName << std::endl;
            exit(1);
        }
        edges.resize(E);
        readCount = fread(begins.data(), sizeof(begins[0]), V, f);
        if (readCount != V)
        {
            std::cerr << "File format error: " << fileName << std::endl;
            exit(1);
        }
        readCount = fread(degrees.data(), sizeof(degrees[0]), V, f);
        if (readCount != V)
        {
            std::cerr << "File format error: " << fileName << std::endl;
            exit(1);
        }

        readCount = fread(edges.data(), sizeof(edgeEle), E, f);
        if (readCount != E)
        {
            std::cerr << "File format error, egde size error: " << fileName
                      << std::endl;
            exit(1);
        }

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

        readCount = sscanf(buffer, "%d %d", &V, &E);
        if (readCount != 2)
        {
            cerr << "error in readFromFile" << endl;
            exit(1);
        }
        g.vertices.resize(V - 1);
        std::iota(g.vertices.begin(), g.vertices.end(), 1U);
        begins.resize(V);
        degrees.resize(V, 0);
        // vector<vector<edgeEle>> tempEdges(V);
        edges.resize(2 * E);

        // First save the location of the file.
        auto fpos = ftell(f);
        // First calculate the degree of each vertex, then save the edges.
        for (auto i = 0U; i < E; i++)
        {
            vID_t  u, v;
            double p;
            ptr = fgets(buffer, 128, f);
            if (ptr != buffer)
            {
                cerr << "error in readFromFile" << endl;
                exit(1);
            }
            readCount = sscanf(buffer, "%d %d %lf", &u, &v, &p);
            if (readCount != 3)
            {
                cerr << "error in readFromFile" << endl;
                exit(1);
            }
            if (u == v) continue;
            degrees[u]++;
            degrees[v]++;
        }
        decltype(E) cur = 0;
        for (auto v = 0U; v < V; v++)
        {
            begins[v]  = cur;
            cur       += degrees[v];
        }
        fseek(f, fpos, SEEK_SET);
        for (auto i = 0U; i < E; i++)
        {
            vID_t  u, v;
            double p;
            // 之前检查过了，这就不检查了
            ptr       = fgets(buffer, 128, f);
            readCount = sscanf(buffer, "%d %d %lf", &u, &v, &p);
            if (u == v) continue;
            assert(begins[u] < 2 * E && begins[v] < 2 * E);
            edges[begins[u]++] = {v, double2Prob(p)};
            edges[begins[v]++] = {u, double2Prob(p)};
        }

        fclose(f);

        cur = 0;
        for (auto v = 0U; v < V; v++)
        {
            begins[v]  = cur;
            cur       += degrees[v];
            std::sort(edges.begin() + begins[v],
                edges.begin() + begins[v] + degrees[v], probGreater);
        }
    }

    return g;
}

void GraphNameSpace::saveToFile(UncertainGraph const &g,
    std::string_view                                  filename)
{
    auto f = fopen(filename.data(), "wb");
#if LOGPROB
    auto flag = 'L';
#else
    auto flag = 'P';
#endif
    fwrite(&flag, sizeof(flag), 1, f);
    fwrite(&(g.V), sizeof(g.V), 1, f);
    auto edgesCount = 0U;
    for (auto v : g.vertices) edgesCount += g.degrees[v];
    fwrite(&edgesCount, sizeof(edgesCount), 1, f);
    fwrite(g.begins.data(), sizeof(g.begins[0]), g.V, f);
    fwrite(g.degrees.data(), sizeof(g.degrees[0]), g.V, f);
    for (auto v : g.vertices)
        fwrite(g.edges.data() + g.begins[v], sizeof(edgeEle), g.degrees[v], f);
    fclose(f);
    return;
}

void UncertainGraph::toTopKTauCore(size_t k, prob_t tau)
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
            for (auto e : getEdgesOf(v))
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

vector<vID_t> UncertainGraph::topKCoreDecompose(unsigned int k, prob_t tau,
    vector<vID_t> &vertices)
{
    FakeInfo *fakeVert = static_cast<FakeInfo *>(malloc(sizeof(FakeInfo) * V));
    vector<bool> deleted(V, true);
    topCoreNumber = vector<unsigned int>(V);

    auto maxDegree = 0U;
    for (auto v : vertices) deleted[v] = false;
    for (auto v : vertices)
    {
        fakeVert[v] = getTopNeighbors(v, tau, deleted);
        maxDegree   = std::max(maxDegree, fakeVert[v].fakeDegree);
    }

    LayerHeap<vID_t> lHeap(V, maxDegree);
    for (auto v : vertices) lHeap.insert(v, fakeVert[v].fakeDegree);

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
                    fakeVert[v] = {fd, fp};
                    continue;
                }
            }

            degeneracyOrder.emplace_back(v);
            topCoreNumber[v] = coreNum;
            deleted[v]       = true;

            for (auto [u, p] : getEdgesOf(v))
            {
                if (deleted[u]) continue;
                if (auto [fd, fp] = fakeVert[u]; fd > coreNum && p >= fp)
                {
                    lHeap.move(u, true, fd, fd - 1);
                    fakeVert[u].fakeDegree--;
                }
            }
        }
    }
    free(fakeVert);
    return degeneracyOrder;
}

void UncertainGraph::colorize(std::vector<vID_t> const &order,
    unsigned int                                        coreNum)
{
    color                 = vector<unsigned int>(V, 0);
    auto         maxColor = topCoreNumber[order.back()] + 1;
    vector<bool> colorCount(maxColor + 1, false);
    for (auto it = order.rbegin(); it != order.rend(); ++it)
    {
        int v = *it;

        // All function calls pass in an order that is the degeneracy order.
        if (topCoreNumber[v] < coreNum) break;
        for (auto [u, _] : getEdgesOf(v)) colorCount[color[u]] = true;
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

unsigned int subUG::getSubGraph(vID_t v, UncertainGraph const &g, prob_t tau,
    unsigned int lb, std::vector<bool> const &visited)
{
    EGOtime.start();

    getVerticesTime.start();
    maxProb.clear();
    backward.clear();
    //! To prevent duplicate edges related to 0, v is not added to the forward
    //! set.
    // foreward[v] = 0;
    backward.push_back(v);
    edges.clear();
    begins.clear();
    degrees.clear();
    buff[0] = true;
    for (auto [u, p] : g.getEdgesOf(v))
    {
        if (visited[u]) continue;
        vID_t u0    = backward.size();
        foreward[u] = u0;
        buff[u0]    = true;
        backward.push_back(u);
        // edges[u0].emplace_back(0, p);
        edges.emplace_back(u0, p);
    }

    vertices.resize(backward.size());
    begins.resize(backward.size());
    degrees.resize(backward.size());
    begins[0]  = 0;
    degrees[0] = edges.size();
    std::iota(vertices.begin(), vertices.end(), 0U);
    getVerticesTime.stop();

    copyEdgeTime.start();
    bool changed = false;
    for (auto u0 = 1U; u0 < backward.size(); u0++)
    {
        auto u     = backward[u0];
        begins[u0] = edges.size();
        auto d     = 1U;
        assert(edges.size() >= u0);
        edges.emplace_back(0, edges[u0 - 1].p);
        for (auto [w, p] : g.getEdgesOf(u))
        {
            assert(foreward[w] <= V);
            if (auto w0 = foreward[w]; buff[w0])
            {
                edges.emplace_back(w0, p);
                d++;
            }
        }
        degrees[u0] = d;
        if (d < lb - 1)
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
            auto b = edges.begin() + begins[u0];
            auto e = b + degrees[u0];
            auto newEnd =
                std::remove_if(b, e, [&](edgeEle e) { return !buff[e.v]; });
            degrees[u0] = newEnd - b;
            if (degrees[u0] < lb - 1)
            {
                changed  = true;
                buff[u0] = false;
            }
        }
    }

    for (auto u : vertices) buff[u] = false;
    coPrueTime.stop();

    UBTime.start();
    maxProb.assign(backward.size(), PROB0);
    auto edgeSizeBound = g.maxCoreNumber * (g.maxCoreNumber + 1) / 2;
    for (auto w : vertices)
    {
        for (auto [u, p] : getEdgesOf(w))
        {
            if (u > w) break;
            if (topProb.size() < edgeSizeBound) topProb.push(p);
            else if (topProb.top() < p) { topProb.pop(), topProb.push(p); }
            maxProb[w] = std::max(maxProb[w], p);
            maxProb[u] = std::max(maxProb[u], p);
        }
    }
    unsigned int upperBound =
        std::floor((1 + std::sqrt(1 + 8 * topProb.size())) / 2);
    edgeStack.reserve(topProb.size());
    while (!topProb.empty())
    {
        edgeStack.push_back(topProb.top());
        topProb.pop();
    }
    auto curProb = PROB1;
    for (unsigned int i = 2; i <= upperBound; ++i)
    {
        for (unsigned int j = 1; j < i; ++j)
        {
            curProb *= edgeStack.back();
            edgeStack.pop_back();
        }
        probTable[i] = curProb;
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
