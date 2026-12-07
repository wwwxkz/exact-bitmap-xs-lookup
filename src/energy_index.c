#include "energy_index.h"

typedef struct {
    uint32_t rank;
    uint32_t cell;
} GridCursor;

static inline uint32_t next_cell(const CoordinateMap *map, const NuclideGridPoint *grid,
                                 uint32_t rank, uint32_t points, uint32_t cells)
{
    return rank < points ? cell_of(map_coordinate(map, grid[rank].energy), cells) : UINT32_MAX;
}

bool build_index(EnergyIndex *index, Mode mode, uint32_t bins,
                 uint32_t nuclides, uint32_t points, const NuclideGridPoint *grid)
{
    return build_mapped_index(index, mode, bins, nuclides, points, grid, NULL);
}

bool build_mapped_index(EnergyIndex *index, Mode mode, uint32_t bins,
                        uint32_t nuclides, uint32_t points, const NuclideGridPoint *grid,
                        const CoordinateMap *map)
{
    *index = (EnergyIndex){.mode = mode, .bins = bins, .nuclides = nuclides,
                          .points = points, .map = map};
    const bool use_bitmap = is_bitmap(mode);
    const bool use_compact = is_compact_bitmap(mode);
    const bool use_narrow = mode == NARROW_HASH;
    if (!use_bitmap && !use_compact && !use_narrow &&
        mode != PACKED_HASH && mode != PACKED_BRANCHLESS)
        return false;

    if (!bins || bins > UINT32_MAX / 32 || !nuclides || points < 2 ||
        points > UINT16_MAX || (size_t)bins + 1 > SIZE_MAX / nuclides / sizeof(uint64_t))
        return false;

    size_t slots = (size_t)bins * nuclides;
    if (use_bitmap) {
        index->bytes = slots * sizeof(*index->bitmap);
        index->bitmap = malloc(index->bytes);
    } else if (use_narrow) {
        index->bytes = (slots + nuclides) * sizeof(*index->starts);
        index->starts = malloc(index->bytes);
    } else {
        index->bytes = (slots + (use_compact ? nuclides : 0)) * sizeof(*index->bounds);
        index->bounds = malloc(index->bytes);
    }
    GridCursor *next = malloc((size_t)nuclides * sizeof(*next));
    if ((!index->bitmap && !index->bounds && !index->starts) || !next) {
        free(next);
        free_index(index);
        return false;
    }

    uint32_t width = cells_per_bin(mode);
    uint32_t cells = width * bins;
    for (uint32_t nuc = 0; nuc < nuclides; ++nuc)
        next[nuc] = (GridCursor){0, next_cell(map, grid + (size_t)nuc * points, 0, points, cells)};

    for (uint32_t bin = 0; bin < bins; ++bin) {
        uint32_t cell_start = bin * width;
        uint32_t cell_end = cell_start + width;
        for (uint32_t nuc = 0; nuc < nuclides; ++nuc) {
            size_t slot = (size_t)bin * nuclides + nuc;
            const NuclideGridPoint *points_of_nuc = grid + (size_t)nuc * points;
            uint32_t first = next[nuc].rank;
            uint32_t end = first;
            uint32_t cell = next[nuc].cell;
            uint32_t mask = 0;
            uint32_t tag = 0;

            if (use_bitmap || use_compact) {
                while (cell < cell_end) {
                    uint32_t subcell = cell - cell_start;
                    uint32_t bit = UINT32_C(1) << subcell;
                    if (mask & bit) {
                        if ((mode == BITMAP_SINGLE || mode == BITMAP_DOUBLE ||
                             mode == BITMAP_COMPACT) && tag == 0)
                            tag = subcell + 1;
                        else if (mode == BITMAP_DOUBLE && tag < 64)
                            tag |= (subcell + 1) << 6;
                        else
                            tag = UINT16_MAX;
                    }
                    mask |= bit;
                    ++end;
                    cell = next_cell(map, points_of_nuc, end, points, cells);
                }
            } else {
                while (cell < cell_end) {
                    ++end;
                    cell = next_cell(map, points_of_nuc, end, points, cells);
                }
            }
            next[nuc] = (GridCursor){end, cell};

            if (use_bitmap) {
                uint64_t entry = ((uint64_t)tag << 48) | ((uint64_t)first << 32);
                if (tag == UINT16_MAX) {
                    entry |= end;
                    ++index->ambiguous_bins;
                } else {
                    entry |= mask;
                    index->single_duplicate_bins += tag > 0 && tag <= 32;
                }
                index->bitmap[slot] = entry;
            } else if (use_compact) {
                uint32_t payload = mask;
                if (tag == UINT16_MAX || (mode == BITMAP_MASK16 && mask == UINT16_MAX)) {
                    payload = UINT16_MAX;
                    ++index->ambiguous_bins;
                } else {
                    payload |= tag << 12;
                    index->single_duplicate_bins += tag != 0;
                }
                index->bounds[slot] = first | (payload << 16);
            } else if (use_narrow) {
                index->starts[slot] = (uint16_t)first;
            } else {
                index->bounds[slot] = first | (end << 16);
            }
        }
    }
    if (use_narrow)
        for (uint32_t nuc = 0; nuc < nuclides; ++nuc)
            index->starts[slots + nuc] = (uint16_t)points;
    if (use_compact)
        for (uint32_t nuc = 0; nuc < nuclides; ++nuc)
            index->bounds[slots + nuc] = points;
    free(next);
    return true;
}

void free_index(EnergyIndex *index)
{
    free(index->bitmap);
    free(index->bounds);
    free(index->starts);
    *index = (EnergyIndex){0};
}
