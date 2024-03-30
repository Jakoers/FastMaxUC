#pragma once

#include <cstddef>
#include <vector>
#include <istream>
#include <cstdio>

#include <set>
#include <queue>
#include <memory>
#include <algorithm>
#include <iterator>

#include "../../Graph/include/Graph.hpp"
// #include "utils.hpp"

namespace GraphNameSpace
{
class UncertainGraph : public Graph
{
    friend UncertainGraph buildFromFile_uncertain(std::istream &is,
                                                  bool          needGenProb);
    friend UncertainGraph buildFromFile_uncertain(FILE *f);
    using proabilities_t = std::vector<std::vector<double>>;

public:
    proabilities_t   proabilities;
    std::vector<int> topk_tau_core_degree;
    std::vector<int> topk_tau_core_number;

    UncertainGraph(std::size_t const _VerticesSize) : Graph(_VerticesSize)
    {
        proabilities.resize(_VerticesSize);
        for (auto &row : proabilities)
            row.resize(_VerticesSize);
    }

    UncertainGraph(const UncertainGraph &rhs) :
        Graph(rhs), proabilities(rhs.proabilities),
        topk_tau_core_degree(rhs.topk_tau_core_degree)
    {
    }

    ~UncertainGraph() = default;

    double getEdgeProbability(id_t const from, id_t const to) const
    {
        if (from > verticesSize || to > verticesSize)
            return 0.0;

        return proabilities[from][to];
    }

    int getVertexDegree(id_t const vertex) const { return degree[vertex]; }

    double topKProability(id_t const vertex, std::size_t const k) const
    {
        if (getVertexDegree(vertex) < k)
            return 0.0;
        const auto &neighbors = getVertexNeighbors(vertex);
        std::priority_queue<double, std::vector<double>, std::greater<double>>
            q;
        for (auto u : neighbors)
        {
            auto p = getEdgeProbability(vertex, u);
            if (q.size() < k)
                q.push(p);
            else if (p > q.top())
            {
                q.pop();
                q.push(p);
            }
        }

        auto topKPro = 1.0;
        for (std::size_t i = 0; i < k; ++i)
        {
            topKPro *= q.top();
            q.pop();
        }
        return topKPro;
    }

    /**
     * @brief
     * 转为topk-tau-core，每个顶点在core中的度数存储在topk_tau_core_degree中
     *
     * @param k
     * @param tau
     * @return verticeSet_t 组成core的顶点集
     */
    UncertainGraph &toTopkTauCore(size_t k, double tau);

protected:
    UncertainGraph(verticeSet_t &&_vertices, edgeSet_t &&_edges,
                   std::size_t _verticesSize, std::vector<int> &&degree,
                   std::vector<std::vector<double>> &&_proabilities) :
        Graph(std::move(_vertices), std::move(_edges), _verticesSize,
              std::move(degree)),
        proabilities(_proabilities)
    {
    }
};

UncertainGraph buildFromFile_uncertain(std::istream &is,
                                       bool          needGenProb = false);
UncertainGraph buildFromFile_uncertain(FILE *f);

/**
 * @brief Get the Degeneracy Order object
 *
 * @param g
 * @return std::vector<id_t>
 */
std::vector<id_t> getDegeneracyOrder(UncertainGraph &g, double tau);

std::vector<int> &getColor(UncertainGraph    &g,
                           std::vector<id_t> &degeneracyOrder);
} // namespace GraphNameSpace
