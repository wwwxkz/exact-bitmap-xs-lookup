#ifndef ENERGY_INDEX_H
#define ENERGY_INDEX_H

#include "coordinate_map.h"
#include <stdbool.h>

typedef enum {
    NUCLIDE_SEARCH, OFFICIAL_HASH, PACKED_HASH, PACKED_BRANCHLESS,
    BITMAP_RANK, BITMAP_FUSED, BITMAP_SINGLE, UNIONIZED_SEARCH, NARROW_HASH,
    BITMAP_DOUBLE, BITMAP_COMPACT, BITMAP_MASK16
} Mode;

typedef struct {
    Mode mode;
    uint32_t bins;
    uint32_t nuclides;
    uint32_t points;
    uint16_t *starts;
    uint32_t *bounds;
    uint64_t *bitmap;
    size_t bytes;
    size_t ambiguous_bins;
    size_t single_duplicate_bins;
    const CoordinateMap *map;
} EnergyIndex;

typedef struct {
    uint32_t bin;
    uint32_t subcell;
    uint32_t preceding;
} Query;

// The nuclide grids must be sorted and their energies finite in [0, 1].
bool build_index(EnergyIndex *index, Mode mode, uint32_t bins,
                 uint32_t nuclides, uint32_t points, const NuclideGridPoint *grid);
bool build_mapped_index(EnergyIndex *index, Mode mode, uint32_t bins,
                        uint32_t nuclides, uint32_t points, const NuclideGridPoint *grid,
                        const CoordinateMap *map);
void free_index(EnergyIndex *index);

// Using the same monotone map for points and queries avoids rounded-edge
// disagreement between a bin's construction and the query path.
static inline uint32_t cell_of(double energy, uint32_t cells)
{
    uint32_t cell = (uint32_t)(energy * cells);
    return cell < cells ? cell : cells - 1;
}

static inline bool is_bitmap(Mode mode)
{
    return mode == BITMAP_RANK || mode == BITMAP_FUSED ||
           mode == BITMAP_SINGLE || mode == BITMAP_DOUBLE;
}

static inline bool is_compact_bitmap(Mode mode)
{
    return mode == BITMAP_COMPACT || mode == BITMAP_MASK16;
}

static inline uint32_t cells_per_bin(Mode mode)
{
    if (mode == BITMAP_COMPACT)
        return 12;
    if (mode == BITMAP_MASK16)
        return 16;
    return is_bitmap(mode) ? 32 : 1;
}

static inline Query make_query(double energy, uint32_t bins, Mode mode)
{
    uint32_t width = cells_per_bin(mode);
    uint32_t cell = cell_of(energy, bins * width);
    uint32_t subcell = cell % width;
    return (Query){cell / width, subcell, (UINT32_C(1) << subcell) - 1};
}

// Rank is the number of points <= energy. Clip its predecessor to select
// the first or last interpolation interval for extrapolation.
static inline uint32_t bracket(uint32_t rank, uint32_t points)
{
    uint32_t lo = rank > 0 ? rank - 1 : 0;
    return lo < points - 2 ? lo : points - 2;
}

static inline uint32_t upper_bound_rank(const NuclideGridPoint *grid,
                                        double energy, uint32_t first, uint32_t end)
{
    while (first < end) {
        uint32_t mid = first + (end - first) / 2;
        if (grid[mid].energy <= energy)
            first = mid + 1;
        else
            end = mid;
    }
    return first;
}

static inline uint32_t branchless_rank(const NuclideGridPoint *grid,
                                       double energy, uint32_t first, uint32_t end)
{
    uint32_t count = end - first;
    while (count > 1) {
        uint32_t step = count / 2;
        first += step * (grid[first + step - 1].energy <= energy);
        count -= step;
    }
    return first + (count != 0 && grid[first].energy <= energy);
}

static inline uint32_t indexed_bracket(const EnergyIndex *index,
                                       const NuclideGridPoint *grid, double energy,
                                       Query query, uint32_t nuc, Mode mode)
{
    size_t slot = (size_t)query.bin * index->nuclides + nuc;
    uint32_t points = index->points;
    if (mode == NARROW_HASH) {
        uint32_t start = index->starts[slot];
        uint32_t end = index->starts[slot + index->nuclides];
        return bracket(upper_bound_rank(grid, energy, start, end), points);
    }
    if (mode == PACKED_HASH || mode == PACKED_BRANCHLESS) {
        uint32_t entry = index->bounds[slot];
        uint32_t start = (uint16_t)entry;
        uint32_t end = entry >> 16;
        uint32_t rank = mode == PACKED_HASH
            ? upper_bound_rank(grid, energy, start, end)
            : branchless_rank(grid, energy, start, end);
        return bracket(rank, points);
    }
    if (is_compact_bitmap(mode)) {
        uint32_t entry = index->bounds[slot];
        uint32_t start = (uint16_t)entry;
        uint32_t payload = entry >> 16;
        uint32_t mask = mode == BITMAP_COMPACT ? payload & UINT32_C(0x0fff) : payload;
        uint32_t tag = mode == BITMAP_COMPACT ? payload >> 12 : 0;
        if (tag == 15 || payload == UINT16_MAX) {
            uint32_t end = (uint16_t)index->bounds[slot + index->nuclides];
            return bracket(upper_bound_rank(grid, energy, start, end), points);
        }

        uint32_t duplicate = tag - 1;
        uint32_t rank = start + (uint32_t)__builtin_popcount(mask & query.preceding);
        rank += duplicate < query.subcell;
        if (((mask >> query.subcell) & 1) && grid[rank].energy <= energy) {
            ++rank;
            if (duplicate == query.subcell && grid[rank].energy <= energy)
                ++rank;
        }
        return bracket(rank, points);
    }

    uint64_t entry = index->bitmap[slot];
    uint32_t start = (uint16_t)(entry >> 32);
    uint32_t tag = (uint32_t)(entry >> 48);
    if (tag == UINT16_MAX)
        return bracket(upper_bound_rank(grid, energy, start, (uint32_t)entry), points);

    uint32_t mask = (uint32_t)entry;
    uint32_t rank = start + (uint32_t)__builtin_popcount(mask & query.preceding);
    if (mode == BITMAP_DOUBLE) {
        uint32_t first = (tag & 63) - 1;
        uint32_t second = (tag >> 6) - 1;
        rank += (first < query.subcell) + (second < query.subcell);
        if (((mask >> query.subcell) & 1) && grid[rank].energy <= energy) {
            ++rank;
            if ((first == query.subcell || second == query.subcell) &&
                grid[rank].energy <= energy) {
                ++rank;
                if (first == second && grid[rank].energy <= energy)
                    ++rank;
            }
        }
        return bracket(rank, points);
    }
    if (mode == BITMAP_SINGLE) {
        // With tag zero the subtraction wraps, so this adds nothing.
        uint32_t duplicate_cell = tag - 1;
        rank += duplicate_cell < query.subcell;
        if (((mask >> query.subcell) & 1) && grid[rank].energy <= energy) {
            ++rank;
            if (duplicate_cell == query.subcell && grid[rank].energy <= energy)
                ++rank;
        }
        return bracket(rank, points);
    }
    if (mode == BITMAP_RANK) {
        rank += ((mask >> query.subcell) & 1) && grid[rank].energy <= energy;
        return bracket(rank, points);
    }

    // The true bracket is either this candidate or its right neighbor.
    // Compare with its right endpoint, also needed for interpolation.
    uint32_t lo = bracket(rank, points);
    return lo + ((grid[lo + 1].energy <= energy) & (lo < points - 2));
}

#endif
