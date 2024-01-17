#include "UncertainGraph.hpp"

namespace GraphNameSpace
{
UncertainGraph buildFromFile_uncertain(std::istream &is)
{
    std::size_t verticesSize;
    std::size_t edgesSize;
    is >> verticesSize >> edgesSize;
    std::unordered_set<id_t>              vertices;
    std::vector<std::unordered_set<id_t>> edges;
    std::vector<std::vector<double>>      proabilities;
    edges.resize(verticesSize);
    proabilities.resize(verticesSize);
    for (auto &row : proabilities)
    {
        row.resize(verticesSize);
    }
    for (std::size_t _ = 0; _ < edgesSize; _++)
    {
        id_t   u, v;
        double p;
        is >> u >> v >> p;
        edges[u - 1].insert(v - 1);
        edges[v - 1].insert(u - 1);
        proabilities[u - 1][v - 1] = p;
        proabilities[v - 1][u - 1] = p;
    }
    for (id_t i = 1; i <= verticesSize; i++)
    {
        vertices.insert(i);
    }
    return UncertainGraph(std::move(vertices), std::move(edges), verticesSize,
                          std::move(proabilities));
}
} // namespace GraphNameSpace