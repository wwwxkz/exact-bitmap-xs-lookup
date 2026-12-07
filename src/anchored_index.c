#include "anchored_index.h"

size_t directory_bytes(Layout layout, uint32_t bins, uint32_t nuclides, uint32_t long_grids)
{
    size_t count = bins;
    size_t anchor_rows = (count + BINS_PER_TILE - 1) / BINS_PER_TILE + 1;
    switch (layout) {
        case GLOBAL_BOUNDS: return 4 * (count + 1) * nuclides;
        case GLOBAL_BITMAP: return 8 * count * nuclides;
        case TILE_BOUNDS: return (2 * count + 4 * anchor_rows) * nuclides;
        case TILE_BITMAP: return 4 * (count + anchor_rows) * nuclides;
        case MIXED_BOUNDS:
            return 2 * count * nuclides + 4 * (anchor_rows * long_grids + (long_grids ? nuclides : 0));
        case MIXED_BITMAP:
            return 4 * count * nuclides + 4 * (anchor_rows * long_grids + (long_grids ? nuclides : 0));
    }
    abort();
}

static uint32_t grid_cell(GridView view, uint32_t i, uint32_t cells, double min, double scale,
                          const CoordinateMap *map)
{
    return i == view.count ? UINT32_MAX
                           : cell_of(map_coordinate(map, log_coordinate(view.grid[i].energy,
                                                                         min, scale)), cells);
}

bool build_directory(AnchoredIndex *idx, Layout layout, uint32_t bins, uint32_t nuclides,
                     const GridView *grids, double min, double scale, const CoordinateMap *map)
{
    *idx = (AnchoredIndex){.bins = bins, .nuclides = nuclides};
    if (!bins || bins > UINT32_MAX / 32 || !nuclides ||
        bins + (size_t)1 > SIZE_MAX / nuclides / 16)
        return false;
    size_t slots = (size_t)bins * nuclides;
    size_t tiles = ((size_t)bins + BINS_PER_TILE - 1) / BINS_PER_TILE;
    bool mixed = is_mixed(layout);
    bool tiled = mixed || layout == TILE_BITMAP || layout == TILE_BOUNDS;
    uint32_t long_grids = 0;
    for (uint32_t n = 0; n < nuclides; ++n)
        long_grids += grids[n].count > UINT16_MAX;
    idx->anchored_nuclides = mixed ? long_grids : tiled ? nuclides : 0;
    if (idx->anchored_nuclides) {
        idx->anchors = malloc((tiles + 1) * idx->anchored_nuclides * sizeof(*idx->anchors));
        if (!idx->anchors)
            return false;
    }
    if (mixed && long_grids) {
        idx->column = malloc((size_t)nuclides * sizeof(*idx->column));
        if (!idx->column) {
            free_directory(idx);
            return false;
        }
    }
    switch (layout) {
        case GLOBAL_BOUNDS: idx->words = malloc((slots + nuclides) * sizeof(*idx->words)); break;
        case GLOBAL_BITMAP: idx->wide = malloc(slots * sizeof(*idx->wide)); break;
        case TILE_BOUNDS: case MIXED_BOUNDS:
            idx->offsets = malloc(slots * sizeof(*idx->offsets)); break;
        case TILE_BITMAP: case MIXED_BITMAP:
            idx->words = malloc(slots * sizeof(*idx->words)); break;
    }
    if (!idx->words && !idx->wide && !idx->offsets) {
        free_directory(idx);
        return false;
    }
    idx->bytes = directory_bytes(layout, bins, nuclides, long_grids);
    uint32_t width = bitmap_width(layout);
    uint32_t cells = bins * width;
    uint32_t next_column = 0;
    for (uint32_t nuc = 0; nuc < nuclides; ++nuc) {
        GridView view = grids[nuc];
        bool anchored = tiled && (!mixed || view.count > UINT16_MAX);
        uint32_t column = mixed && anchored ? next_column++ : nuc;
        if (mixed && anchored)
            idx->column[nuc] = column;
        if (layout == GLOBAL_BITMAP && view.count >= (UINT32_C(1) << 26)) {
            free_directory(idx);
            return false;
        }
        uint32_t rank = 0, base = 0;
        uint32_t cell = grid_cell(view, rank, cells, min, scale, map);
        for (uint32_t bin = 0; bin < bins; ++bin) {
            size_t slot = (size_t)bin * nuclides + nuc;
            uint32_t first = rank;
            if (anchored && bin % BINS_PER_TILE == 0) {
                base = first;
                idx->anchors[(size_t)(bin / BINS_PER_TILE) * idx->anchored_nuclides + column] = base;
            }
            uint32_t mask = 0, tag = 0;
            uint32_t left = bin * width;
            while (cell < left + width) {
                if (width != 1) {
                    uint32_t subcell = cell - left;
                    uint32_t bit = UINT32_C(1) << subcell;
                    if (mask & bit)
                        tag = tag == 0 ? subcell + 1 : 63;
                    mask |= bit;
                }
                ++rank;
                cell = grid_cell(view, rank, cells, min, scale, map);
            }
            idx->collision_bins += tag == 63;
            if (layout == GLOBAL_BOUNDS) {
                idx->words[slot] = first;
            } else if (layout == GLOBAL_BITMAP) {
                idx->wide[slot] = ((uint64_t)tag << 58) | ((uint64_t)first << 32) |
                                  (tag == 63 ? rank : mask);
            } else {
                uint32_t delta = first - base;
                if (anchored && delta >= OFFSET_ESCAPE) {
                    delta = OFFSET_ESCAPE;
                    ++idx->escape_bins;
                }
                if (layout == TILE_BOUNDS || layout == MIXED_BOUNDS) {
                    idx->offsets[slot] = (uint16_t)delta;
                } else {
                    uint32_t payload = tag == 63 ? UINT16_MAX : mask | (tag << 12);
                    idx->words[slot] = delta | (payload << 16);
                }
            }
        }
        if (anchored)
            idx->anchors[tiles * idx->anchored_nuclides + column] = view.count;
        if (layout == GLOBAL_BOUNDS)
            idx->words[slots + nuc] = view.count;
    }
    return true;
}

void free_directory(AnchoredIndex *idx)
{
    free(idx->anchors);
    free(idx->column);
    free(idx->words);
    free(idx->offsets);
    free(idx->wide);
    *idx = (AnchoredIndex){0};
}
