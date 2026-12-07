#ifndef ANCHORED_INDEX_H
#define ANCHORED_INDEX_H

#include "energy_index.h"

enum { BINS_PER_TILE = 32, OFFSET_ESCAPE = UINT16_MAX };
typedef enum {
    GLOBAL_BOUNDS, TILE_BOUNDS, TILE_BITMAP, GLOBAL_BITMAP, MIXED_BOUNDS, MIXED_BITMAP
} Layout;

typedef struct {
    const NuclideGridPoint *grid;
    uint32_t count;
} GridView;

typedef struct {
    uint32_t bins, nuclides, anchored_nuclides;
    uint32_t *anchors, *column, *words;
    uint16_t *offsets;
    uint64_t *wide;
    size_t bytes, collision_bins, escape_bins;
} AnchoredIndex;

static inline uint32_t bitmap_width(Layout layout)
{
    return layout == TILE_BITMAP || layout == MIXED_BITMAP ? 12 :
           layout == GLOBAL_BITMAP ? 32 : 1;
}

static inline bool is_mixed(Layout layout)
{
    return layout == MIXED_BOUNDS || layout == MIXED_BITMAP;
}

static inline double log_coordinate(double energy, double min, double scale)
{
    double x = log(energy / min) * scale;
    return x < 0 ? 0 : x > 1 ? 1 : x;
}

size_t directory_bytes(Layout layout, uint32_t bins, uint32_t nuclides, uint32_t long_grids);
bool build_directory(AnchoredIndex *idx, Layout layout, uint32_t bins, uint32_t nuclides,
                     const GridView *grids, double min, double scale, const CoordinateMap *map);
void free_directory(AnchoredIndex *idx);

static inline Query anchored_query(double x, uint32_t bins, Layout layout)
{
    uint32_t width = bitmap_width(layout);
    uint32_t cell = cell_of(x, width * bins);
    uint32_t subcell = cell % width;
    return (Query){cell / width, subcell, (UINT32_C(1) << subcell) - 1};
}

static inline uint32_t correct_rank(const NuclideGridPoint *grid, double energy, Query query,
                                    uint32_t start, uint32_t mask, uint32_t tag)
{
    uint32_t extra_cell = tag - 1;
    uint32_t rank = start + (uint32_t)__builtin_popcount(mask & query.preceding);
    rank += extra_cell < query.subcell;
    if (((mask >> query.subcell) & 1) && grid[rank].energy <= energy) {
        ++rank;
        if (extra_cell == query.subcell && grid[rank].energy <= energy)
            ++rank;
    }
    return rank;
}

static inline uint32_t lookup_rank(const AnchoredIndex *idx, GridView view, uint32_t nuc,
                                   double energy, Query query, Layout layout)
{
    const NuclideGridPoint *grid = view.grid;
    size_t row = (size_t)query.bin * idx->nuclides + nuc;
    if (layout == GLOBAL_BOUNDS)
        return upper_bound_rank(grid, energy, idx->words[row], idx->words[row + idx->nuclides]);
    if (layout == GLOBAL_BITMAP) {
        uint64_t word = idx->wide[row];
        uint32_t tag = (uint32_t)(word >> 58);
        uint32_t start = (uint32_t)(word >> 32) & ((UINT32_C(1) << 26) - 1);
        return tag == 63 ? upper_bound_rank(grid, energy, start, (uint32_t)word)
                         : correct_rank(grid, energy, query, start, (uint32_t)word, tag);
    }

    const bool bitmap = layout == TILE_BITMAP || layout == MIXED_BITMAP;
    const bool anchored = !is_mixed(layout) || view.count > UINT16_MAX;
    size_t tile = 0;
    uint32_t base = 0;
    if (anchored) {
        uint32_t column = is_mixed(layout) ? idx->column[nuc] : nuc;
        tile = (size_t)(query.bin / BINS_PER_TILE) * idx->anchored_nuclides + column;
        base = idx->anchors[tile];
    }
    uint32_t entry = bitmap ? idx->words[row] : idx->offsets[row];
    uint32_t offset = (uint16_t)entry;
    if (anchored && offset == OFFSET_ESCAPE)
        return upper_bound_rank(grid, energy, base, idx->anchors[tile + idx->anchored_nuclides]);
    uint32_t start = base + offset;
    if (bitmap && (entry >> 16) != UINT16_MAX)
        return correct_rank(grid, energy, query, start, (entry >> 16) & 4095, entry >> 28);

    uint32_t next = query.bin + 1;
    uint32_t end;
    if (next == idx->bins) {
        end = view.count;
    } else if (anchored && next % BINS_PER_TILE == 0) {
        end = idx->anchors[tile + idx->anchored_nuclides];
    } else {
        uint32_t next_offset = bitmap ? (uint16_t)idx->words[row + idx->nuclides]
                                      : idx->offsets[row + idx->nuclides];
        end = anchored && next_offset == OFFSET_ESCAPE ? idx->anchors[tile + idx->anchored_nuclides]
                                                       : base + next_offset;
    }
    return upper_bound_rank(grid, energy, start, end);
}

#endif
