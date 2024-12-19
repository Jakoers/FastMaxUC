#pragma once
// #include "../UncertainGraph/include/UncertainGraph.hpp"
#include "UncertainGraph.hpp"
// #include "UGM.hpp"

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
using verticeSet_t = std::unordered_set<vID_t>;

std::vector<vID_t> searchMaximumKTauClique(
UncertainGraph &g, unsigned int lowerbound, double tau, algoType algotype);

extern Timer PreProTime;
extern Timer calDgreeTime;
extern Timer heurDgrTime;
extern Timer decompTime;
extern Timer heurDgnTime;
extern Timer coloringTime;
extern Timer heurColorTime;
extern Timer trussTime;

extern Timer brchBndTime;
extern Timer brchOrder;
extern Timer brchUpdate;
extern Timer brchNewAns;
extern Timer brchBound;

extern Timer helperInit;
extern Timer helperCore;
extern Timer helperVert;
extern Timer helperclUB;
extern Timer Helperbrch;
extern Timer helperCand;

extern size_t HeurSize;

extern size_t verticeSize_reduced;
extern size_t verticeSize_beforeBB;

extern size_t iteration;
extern size_t BranchmaxDegree;

extern Timer fastCoreTime;

// extern Timer updateTime;

// extern std::clock_t matrixTime;

} // namespace GraphNameSpace
