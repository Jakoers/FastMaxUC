#pragma once
#include "../UncertainGraph/include/UncertainGraph.hpp"
#include <ctime>

namespace GraphNameSpace
{
verticeSet_t searchMaximumKTauClique(UncertainGraph &g, int k, double tau);

extern std::clock_t preStartTime;
extern std::clock_t HeurStartTime;
extern std::clock_t BBStartTime;
extern std::clock_t BBEndTime;

extern size_t HeuristicSize;

} // namespace GraphNameSpace