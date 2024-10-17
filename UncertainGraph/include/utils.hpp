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
    std::sort(res.begin(), res.end(), [&c](size_t a, size_t b) {
        return c[a] > c[b];
    });
    return res;
}

template <random_access_container Container>
std::vector<std::size_t> argmin(Container c)
{
    std::vector<size_t> res(c.size());
    std::iota(res.begin(), res.end(), 0);
    std::sort(res.begin(), res.end(), [&c](size_t a, size_t b) {
        return c[a] < c[b];
    });
    return res;
}

template <typename T, typename U = std::remove_reference_t<T>>
bool auto_compare(
T &&container, std::initializer_list<typename U::value_type> initlist
)
requires requires(T a, std::initializer_list<typename U::value_type> il) {
    { U(il) } -> std::same_as<U>;
}
{
    U t(initlist);
    return container == t;
}

class osFmtState
{
    friend std::ostream &operator<<(std::ostream &os, osFmtState const &state)
    {
        os.flags(state.flags);
        os.precision(state.precision);
        os.width(state.width);
        os.fill(state.fillChar);
        return os;
    }

public:
    osFmtState(std::ostream const &os) :
    flags(os.flags()), precision(os.precision()), width(os.width()),
    fillChar(os.fill())
    {
    }

private:
    std::ostream::fmtflags const flags;
    std::streamsize const        precision;
    std::streamsize const        width;
    char const                   fillChar;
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

#if __Cplusplus >= 201'703L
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
