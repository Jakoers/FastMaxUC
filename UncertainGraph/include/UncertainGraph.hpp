#pragma once

#include <cstddef>
#include <vector>
#include <istream>

#include <set>
#include <queue>
#include <memory>
#include <algorithm>
#include <iterator>

#include "../../Graph/include/Graph.hpp"
#include "utils.hpp"

namespace GraphNameSpace
{
class UncertainGraph : public Graph
{
    friend UncertainGraph buildFromFile_uncertain(std::istream &is);

public:
    std::vector<std::vector<double>> proabilities;

    UncertainGraph(std::size_t const _VerticesSize) : Graph(_VerticesSize)
    {
        proabilities.resize(_VerticesSize);
        for (auto &row : proabilities)
            row.resize(_VerticesSize);
    }

    UncertainGraph(const UncertainGraph &rhs) :
        Graph(rhs), proabilities(rhs.proabilities)
    {
    }

    ~UncertainGraph() = default;

    double getEdgeProability(id_t const from, id_t const to) const
    {
        if (from > verticesSize || to > verticesSize)
            return 0.0;

        return proabilities[from - 1][to - 1];
    }

    double topKProability(id_t const vertex, std::size_t const k) const
    {
        auto neighbors = getVertexNeighbors(vertex);
        if (neighbors.size() < k)
            return 0.0;
        std::priority_queue<double, std::vector<double>, std::greater<double>>
            q;
        for (auto u : neighbors)
        {
            auto p = getEdgeProability(vertex, u);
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

protected:
    UncertainGraph(std::unordered_set<id_t>              &&_vertices,
                   std::vector<std::unordered_set<id_t>> &&_edges,
                   std::size_t                             _verticesSize,
                   std::vector<std::vector<double>>      &&_proabilities) :
        Graph(std::move(_vertices), std::move(_edges), _verticesSize),
        proabilities(_proabilities)
    {
    }
};

UncertainGraph buildFromFile_uncertain(std::istream &is);
} // namespace GraphNameSpace
