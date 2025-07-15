#pragma once
#include "UncertainGraph.hpp"
#include "Timer.hpp"

#include <ctime>
#include <unordered_set>
#include <concepts>

#include <algorithm>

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

/**
 * @brief A heap that can read all elements directly.
 *
 */
class myLittleHeap
{
public:
    prob_t top() const
    {
        assert(!c.empty());
        return c[0];
    }

    void push(prob_t p)
    {
        c.push_back(p);
        std::push_heap(c.begin(), c.end(), std::greater<prob_t>());
    }

    void pop()
    {
        std::pop_heap(c.begin(), c.end(), std::greater<prob_t>());
        c.pop_back();
    }

    auto size() const { return c.size(); }

    auto empty() const { return c.empty(); }

    void clear() { c.clear(); }

    /**
     * @brief Get all elements stored in the heap.
     *
     * @return std::vector<prob_t> const&
     */
    std::vector<prob_t> const &get() const { return c; }

private:
    std::vector<prob_t> c;
};

class PartCand
{
public:
    /**
     * @brief
     *
     * @param capacity The maximum size of the partial set and candidate set. If
     * there are too many elements when using, an index out-of-bounds error will
     * occur.
     */
    PartCand(unsigned int capacity) : capacity(capacity)
    {
        list.resize(capacity + 1);
        pos.resize(capacity + 1);
    }

    /**
     * @brief Clear both the partial and candidate sets. Then place vertex v
     * into the partial set and add its neighbors to the cnadidate set.
     *
     * @param edges v's edges set
     */
    void setPartCand(std::span<edgeEle const> const &edges)
    {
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
    }

    bool isInPartitial(vID_t v) const noexcept { return pos[v] < PBound; }

    bool isInCandidate(vID_t v) const noexcept
    {
        return pos[v] >= PBound && pos[v] < CBound;
    }

    /**
     * @brief An internal helper class for maintaining state.
     *
     */
    struct state
    {
        unsigned int CBound;
        std::size_t  logPos;
    };

    state saveState() const noexcept { return {CBound, log.size()}; }

    /**
     * @brief Restore the state based on the given state parameter.
     *
     * @param state The state obtained from saveState().
     */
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
     * @brief Add vertex v from the candidate set to the partial set and update
     * the candidate set accordingly.
     *
     * @param v a vertex in the candidate set
     * @param edges the edges of v
     * @param tau The minimum candidate probability of vertices in the new
     * candidate set.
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

    /**
     * @brief Get the product of the k largest candidate probabilities in the
     * candidate set.
     *
     * @param k
     * @return prob_t
     */
    prob_t getMaxCandProb(unsigned int k = 1U) const
    {
        if (k == 0U) return PROB1;
        heap.clear();
        for (auto i = PBound; i < CBound; i++)
        {
            if (heap.size() < k) heap.push(list[i].prob);
            else if (heap.top() < list[i].prob)
            {
                heap.pop();
                heap.push(list[i].prob);
            }
        }

        auto mcp = PROB1;
        for (auto p : heap.get()) mcp *= p;

        return mcp;
    }

    /**
     * @brief Restore to oldstate and remove vertex v, which was newly added to
     * the partial set, from the candidate set.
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

    std::span<CanSetEle const> getCandidate() const noexcept
    {
        return std::span<CanSetEle const>(
        list.begin() + PBound, CBound - PBound);
    }

    auto getPartialSize() const noexcept { return PBound; }

    auto getCandidateSize() const noexcept { return CBound - PBound; }

    verticeSet_t getPartVert() const
    {
        verticeSet_t res;
        for (auto i = 0U; i < PBound; i++) res.insert(list[i].vertex);
        return res;
    }

    bool isCandidateEmpty() const noexcept { return CBound == PBound; }

    void prunByProb(prob_t target, std::vector<prob_t> const &maxProb,
    std::vector<prob_t> const &probTable, unsigned int remain)
    {
        target      /= probTable[remain - 1];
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
     * Check all vertices in the candidate set. If a vertex cannot form a
     * k-clique with sufficiently high probability with other vertices in the
     * candidate set, remove it. Estimate the edge probabilities between this
     * vertex and others in the candidate set using its maximum edge probability
     * in the subgraph g.
     *
     * @param target The minimum value of p_red multiplied by p_green.
     * @param maxProb The maximum edge probability of each vertex.
     * @param k The number of vertices to be selected from the candidate set.
     */
    void prunByProb(
    prob_t target, std::vector<prob_t> const &maxProb, unsigned int k)
    {
        partitionCand([&](unsigned int pos) -> bool
        {
            auto [v, p] = list[pos];
            return (p * (maxProb[v] ^ (k - 1))) >= target;
        });
    }

    void prunByCoreNum(
    unsigned int target, std::vector<unsigned int> const &coreNum)
    {
        partitionCand([&](unsigned int pos) -> bool
        {
            auto [v, p] = list[pos];
            return coreNum[v] >= target;
        });
    }

    /**
     * @brief
     *
     * @param target
     * @param coreNums
     * @return true The partial set contains vertices with a core number less than the target.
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
    mutable myLittleHeap      heap;

    void change2Pos(vID_t v, unsigned position) noexcept
    {
        auto u = list[position].vertex;
        assert(list[pos[v]].vertex == v);
        assert(list[pos[u]].vertex == u);
        std::swap(list[pos[v]], list[position]);
        std::swap(pos[v], pos[u]);
        assert(list[pos[v]].vertex == v);
        assert(list[pos[u]].vertex == u);
    }

    template <typename T>
    requires std::predicate<T, unsigned int>
    void partitionCand(T pred)
    {
        CBound = partitionHelper(PBound, CBound, pred);
    }

    template <typename T>
    requires std::predicate<T, unsigned int>
    unsigned int partitionHelper(unsigned int left, unsigned int right, T pred)
    {
        while (true)
        {
            while (true)
            {
                if (left == right) return left;
                else if (pred(left)) ++left;
                else break;
            }
            --right;
            while (true)
            {
                if (left == right) return left;
                else if (!pred(right)) --right;
                else break;
            }
            change2Pos(list[left].vertex, right);
            ++left;
        }
    }
};

} // namespace GraphNameSpace
