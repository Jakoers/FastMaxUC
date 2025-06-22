#ifndef SYSTEMHANDLER_C92A98B8_B46E_4D6D_80CF_D88262093F1D
#define SYSTEMHANDLER_C92A98B8_B46E_4D6D_80CF_D88262093F1D

#include <cstddef>

#if defined(_WIN32)
#    include <windows.h>
#    include <psapi.h>

std::size_t get_peak_memory_usage()
{
    PROCESS_MEMORY_COUNTERS pmc;
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc)))
        throw std::runtime_error("Failed to get memory info");
    return pmc.PeakWorkingSetSize / 1024; // Convert to KB
}
#else
#    include <sys/resource.h>

/**
 * @brief Get the peak Resident set size(rss). unit: KB
 *
 * @return int
 */
std::size_t get_peak_memory_usage()
{
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss;
}
#endif

#endif /* SYSTEMHANDLER_C92A98B8_B46E_4D6D_80CF_D88262093F1D */
