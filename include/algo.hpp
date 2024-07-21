#pragma once
// #include "../UncertainGraph/include/UncertainGraph.hpp"
#include "UncertainGraph.hpp"
#include <ctime>

namespace GraphNameSpace
{

enum class algoType : bool
{
    core,
    truss
};

std::vector<vID_t> searchMaximumKTauClique(UncertainGraph &g,
                                           unsigned int lowerbound, double tau,
                                           algoType algotype);

extern std::clock_t preStartTime;
extern std::clock_t degenStartTime;
extern std::clock_t colorStartTime;
extern std::clock_t HeurStartTime1;
extern std::clock_t HeurStartTime2;
extern std::clock_t trussStartTime;
extern std::clock_t BBStartTime;
extern std::clock_t BBEndTime;

extern size_t HeuristicSize;

extern size_t verticeSize_reduced;
extern size_t verticeSize_beforeBB;

extern size_t       iteration;
extern std::clock_t updateTime;

} // namespace GraphNameSpace