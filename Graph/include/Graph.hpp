#pragma once

#include <cstddef>
#include <unordered_set>
#include <vector>
#include <numeric>

#include <istream>

namespace GraphNameSpace
{
using id_t = std::size_t;

class Graph
{
    friend Graph buildFromFile(std::istream &is);

public:
    std::unordered_set<id_t>              vertices;
    std::vector<std::unordered_set<id_t>> edges;
    std::size_t                           verticesSize;

    Graph(std::size_t const _verticesSize) :
        edges(std::vector<std::unordered_set<id_t>>(_verticesSize)),
        verticesSize(_verticesSize)
    {
        for (std::size_t i = 1; i <= _verticesSize; i++)
            vertices.insert(i);
    }

    virtual ~Graph() = default;

    std::size_t getVertexDegree(id_t const vertex) const
    {
        return edges[vertex - 1].size();
    }

    std::unordered_set<id_t> getVertexNeighbors(id_t const vertex) const
    {
        std::unordered_set<id_t> neighbors{};
        for (auto v : edges[vertex - 1])
            if (vertices.find(v) != vertices.end())
                neighbors.insert(v);
        return neighbors;
    }

    void induceByVertices(std::unordered_set<id_t> const &vertices)
    {
        std::unordered_set<id_t> newVertices;
        for (auto v : vertices)
            if (this->vertices.find(v) != this->vertices.end())
                newVertices.insert(v);
        this->vertices = newVertices;
    }

protected:
    Graph(std::unordered_set<id_t>              &&_vertices,
          std::vector<std::unordered_set<id_t>> &&_edges,
          std::size_t                             _verticesSize) :
        vertices(_vertices),
        edges(_edges), verticesSize(_verticesSize)
    {
    }
};

Graph buildFromFile(std::istream &is);
}; // namespace GraphNameSpace