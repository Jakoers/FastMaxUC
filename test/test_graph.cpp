#include "UncertainGraph.hpp"
#include "testHead.hpp"

#include <iostream>
#include <cmath>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;

using std::vector;

vector<edgeEle> toEdgeList(vector<std::pair<vID_t, double>> l)
{
    vector<edgeEle> res;
    res.reserve(l.size());
    for (auto &e : l)
    {
#ifdef LOGPROB
        res.emplace_back(e.first, std::log(e.second));
#else
        res.emplace_back(e.first, e.second);
#endif
    }
    return res;
}

bool compareSpanVector(
std::span<edgeEle const> const &a, vector<edgeEle> const &b)
{
    if (a.size() != b.size()) return false;

    for (size_t i = 0; i < a.size(); i++)
    {
        if (a[i] != b[i]) return false;
    }

    return true;
}

void test_readGraph(UncertainGraph const &g)
{
    test_assert(g.V, 9);

    vector<vID_t> vertices_answer = {1, 2, 3, 4, 5, 6, 7, 8};
    vector<vector<std::pair<vID_t, double>>> edges_answer = {
      {{2, 0.9}, {3, 0.9}, {7, 0.9}, {8, 0.9}},
      {{1, 0.9}, {3, 0.9}, {8, 0.9}},
      {{1, 0.9}, {2, 0.9}, {4, 0.9}, {8, 0.9}},
      {{6, 1.0}, {7, 1.0}, {3, 0.9}, {5, 0.9}, {8, 0.9}},
      {{7, 1.0}, {8, 1.0}, {4, 0.9}, {6, 0.9}},
      {{4, 1.0}, {8, 1.0}, {5, 0.9}, {7, 0.9}},
      {{4, 1.0}, {5, 1.0}, {1, 0.9}, {6, 0.9}, {8, 0.9}},
      {{5, 1.0}, {6, 1.0}, {1, 0.9}, {2, 0.9}, {3, 0.9}, {4, 0.9}, {7, 0.9}}
    };

    for (auto v : vertices_answer)
    {
        test_assert_true(
        compareSpanVector(g.getEdgesOf(v), toEdgeList(edges_answer[v - 1])));
    }
}

void test_saveAsBin(UncertainGraph const &g)
{
    saveToFile(g, "test.bin");
    auto const g2 = readFromFile("test.bin");

    vector<vID_t> vertices_answer = {1, 2, 3, 4, 5, 6, 7, 8};
    vector<vector<std::pair<vID_t, double>>> edges_answer = {
      {{2, 0.9}, {3, 0.9}, {7, 0.9}, {8, 0.9}},
      {{1, 0.9}, {3, 0.9}, {8, 0.9}},
      {{1, 0.9}, {2, 0.9}, {4, 0.9}, {8, 0.9}},
      {{6, 1.0}, {7, 1.0}, {3, 0.9}, {5, 0.9}, {8, 0.9}},
      {{7, 1.0}, {8, 1.0}, {4, 0.9}, {6, 0.9}},
      {{4, 1.0}, {8, 1.0}, {5, 0.9}, {7, 0.9}},
      {{4, 1.0}, {5, 1.0}, {1, 0.9}, {6, 0.9}, {8, 0.9}},
      {{5, 1.0}, {6, 1.0}, {1, 0.9}, {2, 0.9}, {3, 0.9}, {4, 0.9}, {7, 0.9}}
    };

    test_assert_true(g2.vertices == vertices_answer);

    for (auto v : vertices_answer)
    {
        test_assert_true(
        compareSpanVector(g2.getEdgesOf(v), toEdgeList(edges_answer[v - 1])));
    }
}

void test_induceByVertices(UncertainGraph &g)
{
    vector<vID_t> vertices_answer = {1, 2, 4, 5, 6};
    auto          temp            = vertices_answer;

    vector<vector<std::pair<vID_t, double>>> edges_answer = {
      {{2, 0.9}},
      {{1, 0.9}},
      {},
      {{6, 1.0}, {5, 0.9}},
      {{4, 0.9}, {6, 0.9}},
      {{4, 1.0}, {5, 0.9}},
      {},
      {}
    };

    g.induceByVertice(std::move(temp));
    for (auto v : vertices_answer)
    {
        test_assert_true(
        compareSpanVector(g.getEdgesOf(v), toEdgeList(edges_answer[v - 1])));
    }
}

void test_topTauDegree(UncertainGraph const &g)
{
    vector<unsigned int> degrees_answer = {2, 2, 2, 4, 4, 4, 4, 4};

    auto constexpr tau = 0.8;

    vector<bool> deleted(g.V, false);

    for (auto v : g.vertices)
#ifdef LOGPROB
        test_assert(
        g.getTopTauDegree(v, std::log(tau), deleted), degrees_answer[v - 1]);
#else
        test_assert(g.getTopTauDegree(v, tau, deleted), degrees_answer[v - 1]);
#endif
}

void test_topKTauCore(UncertainGraph &g)
{
    vector<vID_t>                            vertices_answer = {4, 5, 6, 7, 8};
    vector<vector<std::pair<vID_t, double>>> edges_answer    = {
      {},
      {},
      {},
      {{6, 1.0}, {7, 1.0}, {5, 0.9}, {8, 0.9}},
      {{7, 1.0}, {8, 1.0}, {4, 0.9}, {6, 0.9}},
      {{4, 1.0}, {8, 1.0}, {5, 0.9}, {7, 0.9}},
      {{4, 1.0}, {5, 1.0}, {6, 0.9}, {8, 0.9}},
      {{5, 1.0}, {6, 1.0}, {4, 0.9}, {7, 0.9}}
    };

    auto const k   = 3;
    auto const tau = 0.8;

    g.topTauDegree.resize(g.V);
    vector<bool> deleted(g.V, false);

#ifdef LOGPROB
    for (auto v : g.vertices)
        g.topTauDegree[v] = g.getTopTauDegree(v, std::log(tau), deleted);
    g.toTopKTauCore(k, std::log(tau));
#else
    for (auto v : g.vertices)
        g.topTauDegree[v] = g.getTopTauDegree(v, tau, deleted);
    g.toTopKTauCore(k, tau);
#endif

    for (auto v : vertices_answer)
    {
        test_assert_true(
        compareSpanVector(g.getEdgesOf(v), toEdgeList(edges_answer[v - 1])));
    }
}

void test_coreDecompose(UncertainGraph &g)
{
    constexpr auto tau = 0.8;
#ifdef LOGPROB
    auto dengenOrder = g.topKCoreDecompose(1, std::log(tau), g.vertices);
#else
    auto dengenOrder = g.topKCoreDecompose(1, tau, g.vertices);
#endif

    const decltype(g.topCoreNumber) coreNumber_answer
    = {2, 2, 2, 4, 4, 4, 4, 4};

    for (auto v : g.vertices)
        test_assert_true(g.topCoreNumber[v] == coreNumber_answer[v - 1]);

    for (auto i = 1U; i < dengenOrder.size(); i++)
        test_assert_true(
        g.topCoreNumber[dengenOrder[i]] >= g.topCoreNumber[dengenOrder[i - 1]]);
}

void test_CTCP(UncertainGraph &g)
{
    g.sortEdges(UncertainGraph::SortBy::VertexID);
#if LOGPROB
    g.CTCP(3, std::log(0.8));
#else
    g.CTCP(4, 0.8);
#endif

    vector<vID_t> vertices_answer = {4, 5, 6, 7, 8};

    vector<vector<std::pair<vID_t, double>>> edges_answer = {
      {},
      {},
      {},
      {{5, 0.9}, {6, 1.0}, {7, 1.0}, {8, 0.9}},
      {{4, 0.9}, {6, 0.9}, {7, 1.0}, {8, 1.0}},
      {{4, 1.0}, {5, 0.9}, {7, 0.9}, {8, 1.0}},
      {{4, 1.0}, {5, 1.0}, {6, 0.9}, {8, 0.9}},
      {{4, 0.9}, {5, 1.0}, {6, 1.0}, {7, 0.9}}
    };

    test_assert_true(g.vertices == vertices_answer);
    for (auto v : vertices_answer)
    {
        // cout << "v = " << v << ": ";
        // for (auto [u, p] : g.getEdgesOf(v)) cout << u << "," << p << "\t";
        // cout << endl;
        test_assert_true(
        compareSpanVector(g.getEdgesOf(v), toEdgeList(edges_answer[v - 1])));
    }

    // vID_t v = 4;
}

void test_subgraph() {}

int main(int argc, char *argv[])
{
    if (argc < 3)
    {
        cerr << "Usage: " << argv[0] << " <file> <test_number>" << endl;
        return 1;
    }

    auto g           = readFromFile(argv[1]);
    auto test_number = atoi(argv[2]);
    switch (test_number)
    {
        case 0 : test_readGraph(g); break;
        case 1 : test_saveAsBin(g); break;
        case 2 : test_induceByVertices(g); break;
        case 3 : test_topTauDegree(g); break;
        case 4 : test_topKTauCore(g); break;
        case 5 : test_coreDecompose(g); break;
        case 6 : test_CTCP(g); break;
        default: printf("Unknown test: %d\n", test_number); break;
    }

    return 0;
}
