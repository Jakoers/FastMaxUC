#pragma once

#include <cstddef>
#include <vector>
#include <istream>

#include <set>
#include <queue>
#include <memory>
#include <algorithm>
#include <iterator>

#include "utils.hpp"

namespace UncertainGraph
{
using id_t = std::size_t;
struct Graph
{
    std::set<id_t>                                    vertices;
    std::shared_ptr<std::vector<std::vector<double>>> edges;
    id_t                                              verticesSize;

    Graph(id_t const VerticesSize) :
        verticesSize(VerticesSize),
        edges(std::make_shared<std::vector<std::vector<double>>>(
            VerticesSize, std::vector<double>(VerticesSize, 0.0)))
    {
        for (id_t i = 0; i < verticesSize; ++i)
        {
            vertices.insert(i + 1);
        }
    }

    Graph(const Graph &rhs) :
        vertices(rhs.vertices), edges(rhs.edges), verticesSize(rhs.verticesSize)
    {
    }

    double getEdge(id_t const from, id_t const to) const
    {
        if (from > verticesSize || to > verticesSize)
            return 0.0;

        return (*edges)[from - 1][to - 1];
    }

    std::size_t getVertexDegree(id_t const vertex) const
    {
        std::size_t degree = 0;
        for (auto u : vertices)
        {
            if ((*edges)[vertex - 1][u - 1] != 0.0)
                ++degree;
        }
        return degree;
    }

    std::set<id_t> getNeighbors(id_t const vertex) const
    {
        std::set<id_t> neighbors;
        for (auto u : vertices)
        {
            if ((*edges)[vertex - 1][u - 1] != 0.0)
                neighbors.insert(u);
        }
        return neighbors;
    }

    double topKProbability(id_t const vertex, std::size_t const k) const
    {
        auto neighbors = getNeighbors(vertex);
        if (neighbors.size() < k)
            return 0.0;
        std::priority_queue<double, std::vector<double>, std::greater<double>>
            q;
        for (auto u : neighbors)
        {
            auto p = (*edges)[vertex - 1][u - 1];
            if (q.size() < k)
                q.push(p);
            else if (p > q.top())
            {
                q.pop();
                q.push(p);
            }
        }

        auto topKProb = 1.0;
        for (std::size_t i = 0; i < k; ++i)
        {
            topKProb *= q.top();
            q.pop();
        }
        return topKProb;
    }

    Graph induceByVertices(std::set<id_t> const &vertices) const
    {
        std::set<id_t> newVertices;
        std::set_intersection(this->vertices.begin(), this->vertices.end(),
                              vertices.begin(), vertices.end(),
                              std::inserter(newVertices, newVertices.begin()));
        return Graph(*this, newVertices);
    }

private:
    Graph(const Graph &rhs, const std::set<id_t> &vertices) :
        vertices(vertices), edges(rhs.edges), verticesSize(rhs.verticesSize)
    {
    }
};
} // namespace UncertainGraph

std::istream &operator>>(std::istream &is, UncertainGraph::Graph &graph);