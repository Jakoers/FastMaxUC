#include "Graph.hpp"
#include <algorithm>

using std::vector;

namespace GraphNameSpace
{
Graph buildFromFile(std::istream &is)
{
    std::size_t verticesSize;
    std::size_t edgesSize;
    is >> verticesSize >> edgesSize;
    verticeSet_t vertices;
    edgeSet_t    edges;
    vector<int>  degree(verticesSize + 1, 0);
    edges.resize(verticesSize + 1);
    for (std::size_t _ = 0; _ < edgesSize; _++)
    {
        id_t u, v;
        is >> u >> v;
        edges[u].insert(v);
        edges[v].insert(u);
        degree[u]++;
        degree[v]++;
    }
    for (id_t i = 1; i <= verticesSize; i++)
    {
        vertices.insert(i);
    }
    return Graph(std::move(vertices), std::move(edges), verticesSize,
                 std::move(degree));
}

void Graph::toDAG(std::vector<id_t> &order)
{
    auto tempVertices = vertices;
    for (auto it = order.cbegin(); it != order.cend(); ++it)
    {
        auto &neighbours = getVertexNeighbors(*it);
        tempVertices.erase(*it);
        for (auto jt = neighbours.begin(); jt != neighbours.end();)
        {
            if (tempVertices.find(*jt) == tempVertices.end())
            {
                jt = neighbours.erase(jt);
            }
            else
                ++jt;
        }
    }
}
} // namespace GraphNameSpace