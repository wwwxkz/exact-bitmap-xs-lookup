#ifndef COORDINATE_MAP_H
#define COORDINATE_MAP_H

#include "XSbench_header.h"
#include <float.h>

enum {
    MAP_UNIFORM = 1024,
    MAP_MANTISSA_BITS = 3,
    MAP_SHIFT = 52 - MAP_MANTISSA_BITS,
    MAP_LOG_MIN = (1023 - 64) << MAP_MANTISSA_BITS,
    MAP_LOG_SEGMENTS = 64 << MAP_MANTISSA_BITS,
    MAP_SLOTS = MAP_UNIFORM + MAP_LOG_SEGMENTS
};

typedef struct {
    double left;
    double slope;
    double lower;
    double upper;
} MapSegment;

typedef struct {
    MapSegment segments[MAP_SLOTS];
} CoordinateMap;

_Static_assert(sizeof(double) == sizeof(uint64_t) && FLT_RADIX == 2 &&
               DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024,
               "The coordinate map requires IEEE binary64");

static inline uint32_t map_slot(double energy)
{
    uint64_t bits;
    memcpy(&bits, &energy, sizeof(bits));
    uint32_t code = (uint32_t)((bits & UINT64_C(0x7fffffffffffffff)) >> MAP_SHIFT);
    uint32_t log_segment = code >= MAP_LOG_MIN ? code - MAP_LOG_MIN + 1 : 0;
    if (log_segment > MAP_LOG_SEGMENTS)
        log_segment = MAP_LOG_SEGMENTS;
    uint32_t uniform_segment = (uint32_t)(energy * MAP_UNIFORM);
    if (uniform_segment == MAP_UNIFORM)
        --uniform_segment;
    return uniform_segment + log_segment;
}

// Scaling uses the same rounded expression for knots and queries. The upper
// clamp prevents a rounded overshoot across a join between linear segments.
static inline double map_coordinate(const CoordinateMap *map, double energy)
{
    if (!map)
        return energy;
    const MapSegment *segment = &map->segments[map_slot(energy)];
    double mapped = segment->lower + (energy - segment->left) * segment->slope;
    return mapped < segment->upper ? mapped : segment->upper;
}

void fit_coordinate_map(CoordinateMap *map, const NuclideGridPoint *grid, size_t count);
void fit_coordinate_histogram(CoordinateMap *map, const size_t histogram[MAP_SLOTS],
                              size_t count);

#endif
