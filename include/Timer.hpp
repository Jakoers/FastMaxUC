#ifndef TIMER_ACF53343_4EFA_45E1_9E22_6603F5CCAE69
#define TIMER_ACF53343_4EFA_45E1_9E22_6603F5CCAE69

#include <chrono>
#include <cassert>

template <typename T>
struct is_ratio: std::false_type
{
};

template <int64_t... Ns>
struct is_ratio<std::ratio<Ns...>>: std::true_type
{
};

#if __cplusplus >= 201'703L

template <typename T>
constexpr bool is_ratio_v = is_ratio<T>::value;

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

    void start() noexcept
    {
#ifndef NDEBUG
        assert(!isrunning && "Timer is already running.");
        isrunning = true;
#endif
        epoch = st_clock::now();
    }

    void stop() noexcept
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

#endif /* TIMER_ACF53343_4EFA_45E1_9E22_6603F5CCAE69 */
