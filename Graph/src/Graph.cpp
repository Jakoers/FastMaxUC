#include "Graph.hpp"

namespace GraphNameSpace
{
Graph buildFromFile(std::istream &is)
{
    std::size_t verticesSize;
    std::size_t edgesSize;
    is >> verticesSize >> edgesSize;
    std::unordered_set<id_t>              vertices;
    std::vector<std::unordered_set<id_t>> edges;
    edges.resize(verticesSize);
    for (std::size_t _ = 0; _ < edgesSize; _++)
    {
        id_t u, v;
        is >> u >> v;
        edges[u - 1].insert(v - 1);
        edges[v - 1].insert(u - 1);
    }
    for (id_t i = 1; i <= verticesSize; i++)
    {
        vertices.insert(i);
    }
    return Graph(std::move(vertices), std::move(edges), verticesSize);
}
} // namespace GraphNameSpace