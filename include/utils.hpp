#pragma once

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

#include <chrono>
#include <cassert>

template <typename T> struct is_ratio: std::false_type
{
};

template <int64_t... Ns> struct is_ratio<std::ratio<Ns...>>: std::true_type
{
};

#if __cplusplus >= 201'703L

template <typename T> constexpr bool is_ratio_v = is_ratio<T>::value;

template <typename T>
concept IsRatio = is_ratio_v<T>;

#endif

class Timer
{
#if __cplusplus >= 201'703L
    template <IsRatio TargetUnit = std::chrono::seconds::period>
#else
    template <typename TargetUnit>
#endif
    friend std::ostream &operator<<(std::ostream &os, Timer const &timer)
    {
        return os << timer.elapsedTime<TargetUnit>();
    }

public:
#ifndef NDEBUG
    Timer() :
    elapsed(std::chrono::duration<double>::zero()), epoch(), isrunning(false)
    {
    }
#else
    Timer() : elapsed(std::chrono::duration<double>::zero()), epoch() {}
#endif

    void reset()
    {
        elapsed = {};
        epoch   = {};
    }

    void start()
    {
#ifndef NDEBUG
        assert(!isrunning && "Timer is already running.");
        isrunning = true;
#endif
        epoch = st_clock::now();
    }

    void stop()
    {
#ifndef NDEBUG
        assert(isrunning && "Timer has not been started.");
        isrunning = false;
#endif
        elapsed += st_clock::now() - epoch;
        // epoch    = {};
    }

#if __cplusplus >= 201'703L
    template <IsRatio TargetUnit = std::chrono::seconds::period>
#else
    template <typename TargetUnit = std::chrono::seconds::period>
#endif
    double elapsedTime() const
    {
        return std::chrono::duration_cast<
        std::chrono::duration<double, TargetUnit>>(elapsed)
        .count();
    }

private:
    using st_clock = std::chrono::steady_clock;
    std::chrono::duration<double>     elapsed;
    std::chrono::time_point<st_clock> epoch;
#ifndef NDEBUG
    bool isrunning;
#endif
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
