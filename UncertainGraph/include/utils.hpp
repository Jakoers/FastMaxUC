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

// static inline std::ostream &operator<<(std::ostream &os, osFmtState const
// &state)
// {
//     os.flags(state.flags);
//     os.precision(state.precision);
//     os.width(state.width);
//     os.fill(state.fillChar);
//     return os;
// }
