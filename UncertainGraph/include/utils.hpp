#pragma once

// #include <concepts>
#include <vector>
#include <algorithm>

// template <typename T>
// concept random_access_container = requires(T t) {
//     {
//         t[0]
//     } -> std::same_as<typename T::value_type &>;
//     {
//         t.size()
//     } -> std::same_as<std::size_t>;
//     {
//         t.begin()
//     } -> std::random_access_iterator;
//     {
//         t.end()
//     } -> std::random_access_iterator;
// };

// template <random_access_container Container>
template <typename Container>
std::vector<std::size_t> argmax(Container c)
{
    size_t              n = c.size();
    std::vector<size_t> res(n);
    for (size_t i = 0; i < n; i++)
    {
        res[i] = i;
    }
    std::sort(res.begin(), res.end(),
              [&c](size_t a, size_t b) { return c[a] > c[b]; });
    return res;
}

// template <random_access_container Container>
template <typename Container>
std::vector<std::size_t> argmin(Container c)
{
    size_t              n = c.size();
    std::vector<size_t> res(n);
    for (size_t i = 0; i < n; i++)
    {
        res[i] = i;
    }
    std::sort(res.begin(), res.end(),
              [&c](size_t a, size_t b) { return c[a] < c[b]; });
    return res;
}