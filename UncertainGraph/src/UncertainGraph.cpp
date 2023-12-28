#include "UncertainGraph.hpp"

using namespace UncertainGraph;

std::istream &operator>>(std::istream &is, Graph &graph)
{
    id_t   u, v;
    double prob;
    while (is >> u >> v >> prob)
    {
        (*(graph.edges))[u - 1][v - 1] = prob;
        (*(graph.edges))[v - 1][u - 1] = prob;
    }
    return is;
}