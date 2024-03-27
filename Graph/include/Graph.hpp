#pragma once

#include <cstddef>
#include <unordered_set>
#include <vector>
#include <numeric>

#include <istream>

namespace GraphNameSpace
{
using id_t         = std::size_t;
using verticeSet_t = std::unordered_set<id_t>;
using edgeSet_t    = std::vector<std::unordered_set<id_t>>;

class Graph
{
    friend Graph buildFromFile(std::istream &is);

public:
    verticeSet_t     vertices;
    edgeSet_t        edges;
    std::size_t      verticesSize;
    std::vector<int> degree;
    int              degeneracy;
    std::vector<int> color;

    Graph(std::size_t const _verticesSize) :
        edges(edgeSet_t(_verticesSize + 1)), verticesSize(_verticesSize),
        degree(_verticesSize + 1), degeneracy(0)
    {
        for (std::size_t i = 1; i <= _verticesSize; i++)
            vertices.insert(i);
    }

    virtual ~Graph() = default;

    std::size_t getVertexDegree(id_t const vertex) const
    {
        return edges[vertex].size();
    }

    verticeSet_t &getVertexNeighbors(id_t const vertex)
    {
        // verticeSet_t neighbors{};
        // for (auto v : edges[vertex])
        //     if (vertices.find(v) != vertices.end())
        //         neighbors.insert(v);
        return edges[vertex];
    }

    verticeSet_t const &getVertexNeighbors(id_t const vertex) const
    {
        // verticeSet_t neighbors{};
        // for (auto v : edges[vertex])
        //     if (vertices.find(v) != vertices.end())
        //         neighbors.insert(v);
        return edges[vertex];
    }

    void deleteEdge(id_t from, id_t to)
    {
        edges[from].erase(to);
        edges[to].erase(from);
    }

    /**
     * @brief 将当前的图转为vertices的导出子图
     *
     * @param vertices 当前顶点集的子集
     */
    void induceByVertices(verticeSet_t const &_vertices)
    {
        // verticeSet_t newVertices;
        // for (auto v : vertices)
        //     if (this->vertices.find(v) != this->vertices.end())
        //         newVertices.insert(v);
        // this->vertices = newVertices;
        vertices = _vertices;
        for (auto v : vertices)
        {
            for (auto it = edges[v].begin(); it != edges[v].end();)
            {
                if (vertices.find(*it) == vertices.end())
                {
                    it = edges[v].erase(it);
                }
                else
                {
                    ++it;
                }
            }
        }
    }

    bool isNeighbour(id_t u, id_t v)
    {
        return edges[u].find(v) != edges[u].end();
    }

    verticeSet_t commonNeighbours(id_t u, id_t v)
    {
        verticeSet_t common;
        for (auto u : edges[u])
            if (edges[v].find(u) != edges[v].end())
                common.insert(u);
        return common;
    }

    void toDAG(std::vector<id_t> &order);

protected:
    Graph(verticeSet_t &&_vertices, edgeSet_t &&_edges,
          std::size_t _verticesSize, std::vector<int> &&_degree) :
        vertices(_vertices), edges(_edges), verticesSize(_verticesSize),
        degree(_degree)
    {
    }
};

Graph buildFromFile(std::istream &is);
}; // namespace GraphNameSpace

template <typename T>
bool auto_compare(T container, std::initializer_list<typename T::value_type> initlist)
    requires requires(T a, std::initializer_list<typename T::value_type> il) {
        { T(il) } -> std::same_as<T>;
    }
{
    T t(initlist);
    return container == t;
}
