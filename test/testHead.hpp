#ifndef TESTHEAD_F172743D_088A_44A7_A092_C85050B87C54
#define TESTHEAD_F172743D_088A_44A7_A092_C85050B87C54

#include <iostream>

#define test_assert(expr, expect)                                           \
    {                                                                       \
        decltype(expr) tmp = (expr);                                        \
        if (tmp != expect)                                                  \
            std::cerr << "FAIL: " << #expr << " in " << __PRETTY_FUNCTION__ \
                      << ", expected " << expect << ", got " << tmp         \
                      << std::endl;                                         \
    }

#define test_assert_true(expr)                                              \
    {                                                                       \
        if (!(expr))                                                        \
            std::cerr << "FAIL: " << #expr << " in " << __PRETTY_FUNCTION__ \
                      << ", expected be true, but got false" << std::endl;  \
    }

template <typename T, typename U = std::remove_reference_t<T>>
bool auto_compare(
T &&container, std::initializer_list<typename U::value_type> initlist)
requires requires(T a, std::initializer_list<typename U::value_type> il) {
    { U(il) } -> std::same_as<U>;
}
{
    U t(initlist);
    return container == t;
}

#endif /* TESTHEAD_F172743D_088A_44A7_A092_C85050B87C54 */
