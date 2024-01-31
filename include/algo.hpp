#pragma once
#include "../UncertainGraph/include/UncertainGraph.hpp"

namespace GraphNameSpace
{
verticeSet_t searchMaximumKTauClique(UncertainGraph &g, int k, double tau);
} // namespace GraphNameSpace