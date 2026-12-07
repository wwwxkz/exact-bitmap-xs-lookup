#include "coordinate_map.h"

static double logarithmic_edge(uint32_t edge)
{
    uint64_t bits = (uint64_t)(MAP_LOG_MIN + edge) << MAP_SHIFT;
    double energy;
    memcpy(&energy, &bits, sizeof(energy));
    return energy;
}

void fit_coordinate_map(CoordinateMap *map, const NuclideGridPoint *grid, size_t count)
{
    size_t histogram[MAP_SLOTS] = {0};
    for (size_t i = 0; i < count; ++i)
        ++histogram[map_slot(grid[i].energy)];
    fit_coordinate_histogram(map, histogram, count);
}

void fit_coordinate_histogram(CoordinateMap *map, const size_t histogram[MAP_SLOTS],
                              size_t count)
{
    *map = (CoordinateMap){0};
    double left = 0.0;
    size_t preceding = 0;
    uint32_t uniform = 1;
    uint32_t logarithmic = 0;
    while (left < 1.0) {
        double uniform_edge = (double)uniform / MAP_UNIFORM;
        double log_edge = logarithmic_edge(logarithmic);
        double right = fmin(uniform_edge, log_edge);
        uint32_t slot = map_slot(left);
        double lower = (double)preceding / (double)count;
        preceding += histogram[slot];
        double upper = (double)preceding / (double)count;
        map->segments[slot] = (MapSegment){left, (upper - lower) / (right - left),
                                          lower, upper};
        uniform += uniform_edge == right;
        logarithmic += log_edge == right;
        left = right;
    }
}
