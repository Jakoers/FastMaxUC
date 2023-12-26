#include "UncertainGraph.hpp"

std::istream &operator>>(std::istream &is, UncertainGraph &graph)
{
    using id_t = Vertex::id_t;
    id_t   u, v;
    double prob;
    while (is >> u)
    {
        is >> v >> prob;
        graph.vertices.insert(u);
        graph.vertices.insert(v);
        graph.edges[u][v] = prob;
        graph.edges[v][u] = prob;
    }
    return is;
}