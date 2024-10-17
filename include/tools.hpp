#pragma once

#include "UncertainGraph.hpp"

using namespace GraphNameSpace;

bool isKTauClique(const UncertainGraph &g, const std::vector<vID_t> &clique,
                  const int k, const double tau)
{
    int n = clique.size();
    if (n < k)
        return false;

    auto p = 1.0;
    for (auto it = clique.begin(); it != clique.end(); it++)
    {
        for (auto jt = std::next(it); jt != clique.end(); jt++)
        {
            auto v = *it, u = *jt;
            auto kt = g.isNeighbor(v, u);
            if (kt == g.edges[v].end())
            {
                kt = g.isNeighbor(u, v);
                if (kt == g.edges[u].end())
                    return false;
            }

            p *= kt->p;
            if (p < tau)
                return false;
        }
    }
    return true;
}