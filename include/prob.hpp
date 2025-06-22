#ifndef PROB_EF8A5674_E994_482E_B09D_C7A67036B4D3
#define PROB_EF8A5674_E994_482E_B09D_C7A67036B4D3

#include <cmath>
#include <numeric>
#include <cassert>
#include <ostream>

#ifndef LOGPROB
#define LOGPROB 1
#endif

namespace GraphNameSpace
{
class prob_t
{
    friend std::ostream &operator<<(std::ostream &os, prob_t const &p)
    {
#if LOGPROB
        os << std::exp(p.p);
#else
        os << p.p;
#endif
        return os;
    }

    friend inline prob_t double2Prob(double p);

    /**
     * @brief You should use double2Prob
     *
     * @param p
     * @return constexpr prob_t
     */
    friend constexpr prob_t d2P(double p);

public:
    prob_t operator+(prob_t)  = delete;
    prob_t operator+=(prob_t) = delete;
    prob_t operator-(prob_t)  = delete;
    prob_t operator-=(prob_t) = delete;

    constexpr prob_t operator*(prob_t const &rhs) const noexcept
    {
        assert(isValid() && rhs.isValid());
#if LOGPROB
        return p + rhs.p;
#else
        return p * rhs.p;
#endif
    }

    constexpr prob_t &operator*=(prob_t const &rhs) noexcept
    {
        assert(isValid() && rhs.isValid());
#if LOGPROB
        p += rhs.p;
#else
        p *= rhs.p;
#endif
        return *this;
    }

    constexpr prob_t operator/(prob_t const &rhs) const
    {
        assert(isValid() && rhs.isValid());
        // if (rhs == PROB0)
        //     throw std::runtime_error("Division by zero in prob_t::operator/");
#if LOGPROB
        return p - rhs.p;
#else
        return p / rhs.p;
#endif
    }

    constexpr prob_t &operator/=(prob_t const &rhs)
    {
        assert(isValid() && rhs.isValid());
        // if (rhs == PROB0)
        //     throw std::runtime_error("Division by zero in prob_t::operator/=");
#if LOGPROB
        p -= rhs.p;
#else
        p /= rhs.p;
#endif
        return *this;
    }

    /**
     * @brief power operator
     *
     * @param exp
     * @return prob_t
     */
    constexpr prob_t operator^(unsigned int exp) const noexcept
    {
        assert(isValid());
#if LOGPROB
        return p * exp;
#else
        return std::pow(p, exp);
#endif
    }

    constexpr bool operator<(prob_t const &rhs) const noexcept
    {
        // assert(isValid());
        return p < rhs.p;
    }

    constexpr bool operator<=(prob_t const &rhs) const noexcept
    {
        // assert(isValid());
        return p <= rhs.p;
    }

    constexpr bool operator>(prob_t const &rhs) const noexcept
    {
        // assert(isValid());
        return p > rhs.p;
    }

    constexpr bool operator>=(prob_t const &rhs) const noexcept
    {
        // assert(isValid());
        return p >= rhs.p;
    }

    constexpr bool operator==(prob_t rhs) const noexcept
    {
        return p == rhs.p;
        // HACK
        // ! 我赌它可以直接比较
        // auto a = std::fabs(p - rhs.p);
        // auto b = std::numeric_limits<decltype(p)>::epsilon()
        //        * std::fabs(std::max(p, rhs.p));
        // return a <= b;
    }

    constexpr void setInvalid() noexcept { p = -p; }

    constexpr bool isValid() const noexcept(noexcept(std::signbit(1.0)))
    {
#if LOGPROB
        return std::signbit(p);
#else
        return !std::signbit(p);
#endif
    }

    constexpr prob_t getRealProb() const noexcept(noexcept(isValid()))
    {
        if (isValid()) return p;
        else return -p;
    }

private:
    double p;

    constexpr prob_t(double value) : p(value) {}
};

// std::log 在c++26才被标记为constexpr
inline prob_t double2Prob(double p)
{
#if LOGPROB
    if (p == 1.0) return prob_t(-0.0);
    else return prob_t(std::log(p));
#else
    return prob_t(p);
#endif
}

constexpr prob_t d2P(double p) { return p; }

#if LOGPROB
constexpr prob_t const PROB0 = d2P(-std::numeric_limits<double>::infinity());
constexpr prob_t const PROB1 = d2P(-0.0);
#else
constexpr prob_t const PROB0 = d2P(0.0);
constexpr prob_t const PROB1 = d2P(1.0);
#endif

} // namespace GraphNameSpace

#endif /* PROB_EF8A5674_E994_482E_B09D_C7A67036B4D3 */
