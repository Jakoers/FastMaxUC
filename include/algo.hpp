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

    CanSetEle(vID_t v = 0U, prob_t p = PROB0) : vertex(v), prob(p) {}

    bool operator==(CanSetEle const &rhs) const = default;
};

using CanSet_t     = std::vector<CanSetEle>;
using verticeSet_t = std::unordered_set<vID_t>;

std::vector<vID_t> searchMaximumKTauClique(
UncertainGraph &g, prob_t tau, algoType algotype);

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
extern size_t HeurDegreSize;
extern size_t HeurDegenSize;
extern size_t HeurColorSize;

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
        log.clear();
        PBound = 1;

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

    // unsigned int getCPos() const { return CBound; }

    struct state
    {
        unsigned int CBound;
        std::size_t  logPos;
    };

    state saveState() const { return {CBound, log.size()}; }

    void restore(state state)
    {
        CBound = state.CBound;
        for (auto i = state.logPos; i < log.size(); i++)
        {
            auto [u, p]       = log[i];
            list[pos[u]].prob = p;
        }
        log.resize(state.logPos);
    }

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
                auto tempProb = list[pos[u]].prob * p;
                if (tempProb >= tau)
                {
                    log.emplace_back(u, list[pos[u]].prob);
                    list[pos[u]].prob = tempProb;
                    change2Pos(u, newCBound);
                    newCBound++;
                }
            }
        }
        CBound = newCBound;
    }

    prob_t getMaxCandProb() const
    {
        auto mcp = PROB0;
        for (auto i = PBound; i < CBound; i++)
            mcp = std::max(mcp, list[i].prob);
        return mcp;
    }

    /**
     * @brief 将最后加入已选集的顶点删除，并恢复状态
     *
     * @param oldState
     */
    void delFromPart(state oldState)
    {
        auto [oldCBound, oldLogPos] = oldState;
        PBound--;
        oldCBound--;
        auto v = list[PBound].vertex;
        change2Pos(v, oldCBound);
        CBound = oldCBound;
        for (auto i = oldLogPos; i < log.size(); i++)
        {
            auto [u, p]       = log[i];
            list[pos[u]].prob = p;
        }
        log.resize(oldLogPos);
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
        target      /= probCoff[remain - 1];
        auto curPos  = PBound;
        for (unsigned int i = PBound; i < CBound; i++)
        {
            auto [v, p] = list[i];
            if (p * (maxProb[v] ^ (remain - 1)) >= target)
            {
                change2Pos(v, curPos);
                curPos++;
            }
        }
        CBound = curPos;
    }

    /**
     * @brief
     * 检查可选集内的所有顶点，若该顶点无法与可选集内其他顶点构成概率足够大的k-clique，删除该顶点。
     * 用该顶点在子图g中的最大概率估计它与可选集内其他顶点的边的概率。
     *
     * @param target 示意图内红线和绿线的最大概率容量
     * @param maxProb 每个点的最大概率
     * @param k
     */
    void prunByProb(
    prob_t target, std::vector<prob_t> const &maxProb, unsigned int k)
    {
        auto       left  = PBound;
        auto       right = CBound;
        auto const pred  = [&](unsigned int pos) -> bool
        {
            if (pos == CBound) return false;
            auto [v, p] = list[pos];
            return (p * (maxProb[v] ^ (k - 1))) >= target;
        };
        while (left < right)
        {
            while (left < right && pred(left)) left++;
            while (left < right && !pred(right)) right--;
            if (left < right)
            {
                change2Pos(list[left].vertex, right);
                left++;
                right++;
            }
        }

        CBound = left;
    }

    void prunByCoreNum(
    unsigned int target, std::vector<unsigned int> const &coreNum)
    {
        auto       left  = PBound;
        auto       right = CBound;
        auto const pred  = [&](unsigned int pos) -> bool
        {
            if (pos == CBound) return false;
            auto [v, p] = list[pos];
            return coreNum[v] >= target;
        };
        while (left < right)
        {
            while (left < right && pred(left)) left++;
            while (left < right && !pred(right)) right--;
            if (left != right)
            {
                change2Pos(list[left].vertex, right);
                left++;
                right--;
            }
        }
        CBound = left;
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
    std::vector<CanSetEle>    log;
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
