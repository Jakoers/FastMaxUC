#ifndef UTILS_E27046B4_78E7_4E97_AB37_D6068CACA4FD
#define UTILS_E27046B4_78E7_4E97_AB37_D6068CACA4FD

#include <ostream>
#include <concepts>
#include <vector>
#include <algorithm>
#include <numeric>

template <typename T>
concept random_access_container = requires(T t) {
    { t[0] } -> std::same_as<typename T::value_type &>;
    { t.size() } -> std::same_as<std::size_t>;
    { t.begin() } -> std::random_access_iterator;
    { t.end() } -> std::random_access_iterator;
};

template <random_access_container Container>
std::vector<std::size_t> argmax(Container c)
{
    std::vector<size_t> res(c.size());
    std::iota(res.begin(), res.end(), 0);
    std::sort(
    res.begin(), res.end(), [&c](size_t a, size_t b) { return c[a] > c[b]; });
    return res;
}

template <random_access_container Container>
std::vector<std::size_t> argmin(Container c)
{
    std::vector<size_t> res(c.size());
    std::iota(res.begin(), res.end(), 0);
    std::sort(
    res.begin(), res.end(), [&c](size_t a, size_t b) { return c[a] < c[b]; });
    return res;
}

template <typename T> std::vector<std::size_t> argmax(std::span<T> c)
{
    std::vector<size_t> res(c.size());
    std::iota(res.begin(), res.end(), 0);
    std::sort(
    res.begin(), res.end(), [&c](size_t a, size_t b) { return (c[a] > c[b]); });
    return res;
}

template <typename T, typename F>
std::vector<std::size_t> argmax(std::span<T> c, F cmp)
{
    std::vector<size_t> res(c.size());
    std::iota(res.begin(), res.end(), 0);
    std::sort(res.begin(), res.end(),
    [&c, &cmp](size_t a, size_t b) { return cmp(c[a], c[b]); });
    return res;
}

class osFmtState
{
    friend std::ostream &operator<<(
    std::ostream &os, osFmtState const &state) noexcept
    {
        os.flags(state.flags);
        os.precision(state.precision);
        os.width(state.width);
        os.fill(state.fillChar);
        return os;
    }

    friend osFmtState &operator<<(
    osFmtState &state, std::ostream const &os) noexcept
    {
        state.flags     = os.flags();
        state.precision = os.precision();
        state.width     = os.width();
        state.fillChar  = os.fill();
        return state;
    }

public:
    explicit osFmtState(std::ostream const &os) noexcept :
    flags(os.flags()), precision(os.precision()), width(os.width()),
    fillChar(os.fill())
    {
    }

    osFmtState operator=(std::ostream const &os) noexcept
    {
        return osFmtState(os);
    }

private:
    std::ostream::fmtflags flags;
    std::streamsize        precision;
    std::streamsize        width;
    char                   fillChar;
};

// std::pair<>'s hash method is copied from
// https://www.zhihu.com/question/30921173/answer/1248680260

#include <utility>
#include <functional>

template <typename T> void hash_combine(std::size_t &seed, T const &v)
{
    seed ^= std::hash<T>()(v) + 0x9e'37'79'b9 + (seed << 6) + (seed >> 2);
}

template <typename T> void hash_val(std::size_t &seed, T const &val)
{
    hash_combine(seed, val);
}

template <typename T, typename... Types>
void hash_val(std::size_t &seed, T const &val, Types const &...args)
{
    hash_combine(seed, val);
    hash_val(seed, args...);
}

namespace std
{
template <typename T1, typename T2> struct hash<std::pair<T1, T2>>
{
    std::size_t operator()(std::pair<T1, T2> const &p) const
    {
        std::size_t seed = 0;
        hash_val(seed, p.first, p.second);
        return seed;
    }
};
} // namespace std

template <typename T> struct LayerHeap
{
    LayerHeap(int V, size_t maxDegree)
    {
        layers.resize(maxDegree + 1);
        position.resize(V);
    }

    void insert(T v, unsigned int layer)
    {
        assert(layer < layers.size());
        position[v] = layers[layer].size();
        layers[layer].emplace_back(v, false);
    }

    std::pair<T, bool> get(int layer) { return layers[layer].back(); }

    void pop(int layer) { layers[layer].pop_back(); }

    void move(T v, bool fake, int from, int to)
    {
        auto w                    = layers[from].back();
        layers[from][position[v]] = w;
        position[w.first]         = position[v];
        layers[from].pop_back();

        position[v] = layers[to].size();
        layers[to].emplace_back(v, fake);
        return;
    }

    std::vector<int>                             position;
    std::vector<std::vector<std::pair<T, bool>>> layers;
};

struct FakeInfo
{
    unsigned int fakeDegree;
    double       fakeProb;

#ifdef LOGPROB
    constexpr FakeInfo() :
    fakeDegree(0), fakeProb(-std::numeric_limits<double>::infinity())
    {
    }
#else
    constexpr FakeInfo() : fakeDegree(0), fakeProb(0.0) {}
#endif

    FakeInfo(unsigned int d, double p) : fakeDegree(d), fakeProb(p) {}

    FakeInfo(std::pair<unsigned int, double> p) :
    fakeDegree(p.first), fakeProb(p.second)
    {
    }
};

#endif /* UTILS_E27046B4_78E7_4E97_AB37_D6068CACA4FD */
