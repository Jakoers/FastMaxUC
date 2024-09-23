#pragma once
// #include "../UncertainGraph/include/UncertainGraph.hpp"
#include "UncertainGraph.hpp"
#include "UGM.hpp"

#include <ctime>

#include <unordered_set>

namespace GraphNameSpace
{

enum class algoType : int
{
    core  = 0,
    truss = 1
};

struct CanSetEle
{
    vID_t  vertex;
    double prob;
};

using CanSet_t     = std::vector<CanSetEle>;
using verticeSet_t = std::unordered_set<unsigned int>;

std::vector<vID_t> searchMaximumKTauClique(
UncertainGraph &g, unsigned int lowerbound, double tau, algoType algotype
);

extern std::clock_t preStart;
extern std::clock_t degenStart;
extern std::clock_t colorStart;
extern std::clock_t HeurDegenStart;
extern std::clock_t HeurColorStart;
extern std::clock_t trussStartTime;
extern std::clock_t BBStart;
extern std::clock_t BBEnd;

extern size_t HeuristicSize;

extern size_t verticeSize_reduced;
extern size_t verticeSize_beforeBB;

extern size_t       iteration;
extern std::clock_t updateTime;
extern std::clock_t matrixTime;

} // namespace GraphNameSpace
