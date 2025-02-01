#pragma once
#include "UncertainGraph.hpp"
#include "Timer.hpp"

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
    prob_t prob;

    bool operator==(CanSetEle const &rhs) const = default;
};

using CanSet_t     = std::vector<CanSetEle>;
using verticeSet_t = std::unordered_set<vID_t>;

std::vector<vID_t> searchMaximumKTauClique(
UncertainGraph &g, double tau, algoType algotype);

extern Timer PreProTime;
extern Timer calDgreeTime;
extern Timer heurDgrTime;
extern Timer decompTime;
extern Timer heurDgnTime;
extern Timer coloringTime;
extern Timer heurColorTime;
extern Timer edgeSortTime;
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

class PartCand
{
public:
    PartCand(unsigned int capacity) : capacity(capacity)
    {
        list.resize(capacity + 1);
        pos.resize(capacity + 1);
    }

    /**
     * @brief Set the Part Cand object
     *
     * @param edges subUG的0号点的边
     */
    void setPartCand(std::span<edgeEle const> const &edges)
    {
        // unsigned int n = edges.size();
        list[0] = {0, PROB1};
        pos[0]  = 0;
        PBound  = 1;

        std::fill(pos.begin() + 1, pos.end(), capacity + 1);

        unsigned int curPos = 1;
        for (auto [v, p] : edges)
        {
            list[curPos] = {v, p};
            pos[v]       = curPos;
            curPos++;
        }

        CBound = curPos;
        // while (curPos <= capacity) pos[curPos++] = capacity + 1;
    }

    bool isInPartitial(vID_t v) const { return pos[v] < PBound; }

    bool isInCandidate(vID_t v) const
    {
        return pos[v] >= PBound && pos[v] < CBound;
    }

    unsigned int getCPos() const { return CBound; }

    void restoreCPos(unsigned int pos) { CBound = pos; }

    /**
     * @brief 将可选集的v加入到已选集中并更新可选集
     *
     * @param v
     * @param edges v的边集
     * @param tau
     */
    void addToPart(vID_t v, std::span<edgeEle const> const &edges, prob_t tau)
    {
        assert(isInCandidate(v));
        change2Pos(v, PBound);
        PBound++;
        auto newCBound = PBound;
        for (auto [u, p] : edges)
        {
            if (isInCandidate(u))
            {
                list[pos[u]].prob = pbMul(list[pos[u]].prob, p);
                if (list[pos[u]].prob >= tau)
                {
                    change2Pos(u, newCBound);
                    newCBound++;
                }
            }
        }
        CBound = newCBound;
    }

    void delFromPart(
    vID_t v, std::span<edgeEle const> const &edges, unsigned int oldCBound)
    {
        assert(isInPartitial(v));
        PBound--;
        oldCBound--;
        change2Pos(v, PBound);
        change2Pos(v, oldCBound);
        CBound = oldCBound;
        for (auto [u, p] : edges)
        {
            if (isInCandidate(u))
                list[pos[u]].prob = pbDiv(list[pos[u]].prob, p);
        }
    }

    std::vector<vID_t> getCandVert() const
    {
        std::vector<vID_t> res;
        res.reserve(CBound - PBound);
        for (auto i = PBound; i < CBound; i++) res.push_back(list[i].vertex);
        return res;
    }

    std::span<CanSetEle const> getCandidate() const
    {
        return std::span<CanSetEle const>(
        list.begin() + PBound, CBound - PBound);
    }

    auto getPartialSize() const { return PBound; }

    auto getCandidateSize() const { return CBound - PBound; }

    verticeSet_t getPartVert() const
    {
        verticeSet_t res;
        for (auto i = 0U; i < PBound; i++) res.insert(list[i].vertex);
        return res;
    }

    bool isCandidateEmpty() const { return CBound == PBound; }

    void prunByProb(prob_t target, std::vector<prob_t> const &maxProb,
    std::vector<prob_t> const &probCoff, unsigned int remain)
    {
        target      = pbDiv(target, probCoff[remain - 1]);
        auto curPos = PBound;
        for (unsigned int i = PBound; i < CBound; i++)
        {
            auto [v, p] = list[i];
            if (pbMul(p, pbPow(maxProb[v], remain - 1)) >= target)
            {
                change2Pos(v, curPos);
                curPos++;
            }
        }
        CBound = curPos;
    }

    void prunByCoreNum(
    unsigned int target, std::vector<unsigned int> const &coreNum)
    {
        auto curPos = PBound;
        for (auto i = PBound; i < CBound; i++)
        {
            auto v = list[i].vertex;
            if (coreNum[v] >= target)
            {
                change2Pos(v, curPos);
                curPos++;
            }
        }
        CBound = curPos;
    }

    /**
     * @brief
     *
     * @param target
     * @param coreNums
     * @return true 已选集有core number 小于target的点
     * @return false
     */
    bool checkByCoreNum(
    unsigned int target, std::vector<unsigned int> const &coreNums) const
    {
        for (auto i = 0U; i < PBound; i++)
        {
            if (coreNums[list[i].vertex] < target) return true;
        }

        return false;
    }

    auto getVertProb(vID_t v) const { return list[pos[v]].prob; }

private:
    std::vector<CanSetEle>    list;
    std::vector<unsigned int> pos;
    unsigned int              capacity;
    unsigned int              PBound;
    unsigned int              CBound;

    void change2Pos(vID_t v, unsigned position)
    {
        auto u = list[position].vertex;
        assert(list[pos[v]].vertex == v);
        assert(list[pos[u]].vertex == u);
        std::swap(list[pos[v]], list[position]);
        std::swap(pos[v], pos[u]);
        assert(list[pos[v]].vertex == v);
        assert(list[pos[u]].vertex == u);
    }
};

} // namespace GraphNameSpace
