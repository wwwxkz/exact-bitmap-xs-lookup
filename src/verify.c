#include "workload.h"

typedef struct {
    uint64_t queries;
    uint64_t fallback;
    uint64_t occupied;
    uint64_t duplicated_cell;
} PathCounts;

static void require(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "%s\n", message);
        exit(EXIT_FAILURE);
    }
}

static void check_lookup(const EnergyIndex *index, const NuclideGridPoint *grid,
                         uint32_t nuc, double energy, uint32_t expected, Mode mode)
{
    Query query = make_query(energy, index->bins, mode);
    uint32_t got = indexed_bracket(index, grid, energy, query, nuc, mode);
    if (got != expected) {
        fprintf(stderr, "Bracket error: mode=%d nuc=%u E=%.17g got=%u expected=%u\n",
                mode, nuc, energy, got, expected);
        exit(EXIT_FAILURE);
    }
}

static EnergyIndex index_from(const Workload *work, Mode mode, uint32_t bins)
{
    EnergyIndex index;
    require(build_index(&index, mode, bins, work->input.n_isotopes,
                        work->input.n_gridpoints, work->data.nuclide_grid),
            "Cannot build test index");
    return index;
}

static void edge_cases(void)
{
    const double grids[][8] = {
        {0.124, 0.156, 0.215, 0.375, 0.500, 0.751, 0.972, 0.975},
        {0.100, 0.101, 0.102, 0.250, 0.375, 0.500, 0.751, 0.972},
        {0.100, 0.101, 0.222, 0.223, 0.500, 0.751, 0.970, 1.000},
        {0.000, 0.125, 0.250, 0.375, 0.500, 0.751, 0.875, 1.000},
        {0.000, 0.125, 0.125, 0.500, 0.500, 0.751, 1.000, 1.000},
        {0.100, 0.125, 0.250, 0.375, 0.500, 0.751, 0.978, 0.991},
    };
    const uint32_t nuclides = sizeof(grids) / sizeof(grids[0]);
    const uint32_t points = sizeof(grids[0]) / sizeof(grids[0][0]);
    NuclideGridPoint grid[sizeof(grids) / sizeof(double)];
    for (uint32_t nuc = 0; nuc < nuclides; ++nuc)
        for (uint32_t i = 0; i < points; ++i)
            grid[nuc * points + i].energy = grids[nuc][i];

    const uint32_t bin_counts[] = {1, 4, 17};
    const Mode modes[] = {PACKED_HASH, PACKED_BRANCHLESS, BITMAP_RANK,
                          BITMAP_FUSED, BITMAP_SINGLE, NARROW_HASH};
    uint64_t checked = 0;
    for (size_t m = 0; m < sizeof(modes) / sizeof(modes[0]); ++m) {
        for (size_t b = 0; b < sizeof(bin_counts) / sizeof(bin_counts[0]); ++b) {
            uint32_t bins = bin_counts[b];
            EnergyIndex index;
            require(build_index(&index, modes[m], bins, nuclides, points, grid),
                    "Could not allocate edge-case index");
            if (modes[m] == BITMAP_SINGLE && bins == 1) {
                require(index.ambiguous_bins >= 2, "Multiple-duplicate test was not exercised");
                require(index.single_duplicate_bins >= 2, "Single-duplicate test was not exercised");
            }
            for (uint32_t nuc = 0; nuc < nuclides; ++nuc) {
                const NuclideGridPoint *slice = grid + nuc * points;
                uint32_t cells = bins * 32;
                for (uint32_t i = 0; i <= cells + points; ++i) {
                    double energy = i <= cells ? (double)i / cells
                                               : slice[i - cells - 1].energy;
                    const double queries[] = {nextafter(energy, -INFINITY), energy,
                                              nextafter(energy, INFINITY)};
                    for (size_t q = 0; q < sizeof(queries) / sizeof(queries[0]); ++q) {
                        if (queries[q] < 0.0 || queries[q] > 1.0)
                            continue;
                        uint32_t rank = 0;
                        while (rank < points && slice[rank].energy <= queries[q])
                            ++rank;
                        check_lookup(&index, slice, nuc, queries[q],
                                     bracket(rank, points), modes[m]);
                        ++checked;
                    }
                }
            }
            free_index(&index);
        }
    }

    NuclideGridPoint *long_grid = calloc(UINT16_MAX, sizeof(*long_grid));
    require(long_grid != NULL, "Cannot allocate large edge-case grid");
    for (uint32_t i = 0; i < UINT16_MAX; ++i)
        long_grid[i].energy = (double)i / (UINT16_MAX - 1);
    for (size_t m = 0; m < sizeof(modes) / sizeof(modes[0]); ++m) {
        EnergyIndex index;
        require(!build_index(&index, modes[m], 1, 1, UINT16_MAX + 1u, long_grid),
                "The packed-index point limit was not enforced");
        require(build_index(&index, modes[m], 1, 1, UINT16_MAX, long_grid),
                "The maximum packed rank should be representable");
        for (uint32_t k = 0; k < UINT16_MAX; ++k) {
            check_lookup(&index, long_grid, 0, long_grid[k].energy,
                         bracket(k + 1, UINT16_MAX), modes[m]);
            ++checked;
        }
        free_index(&index);
        require(build_index(&index, modes[m], 17, 1, 2, long_grid),
                "Two-point grid should be supported");
        check_lookup(&index, long_grid, 0, 0.0, 0, modes[m]);
        check_lookup(&index, long_grid, 0, 1.0, 0, modes[m]);
        checked += 2;
        free_index(&index);
    }
    free(long_grid);
    printf("edge_cases,all,%llu\n", (unsigned long long)checked);
}

static uint64_t check_grid_knots(const Workload *work, uint32_t bins)
{
    const Mode modes[] = {PACKED_HASH, BITMAP_SINGLE};
    uint64_t checked = 0;
    uint32_t points = (uint32_t)work->input.n_gridpoints;
    for (size_t m = 0; m < sizeof(modes) / sizeof(modes[0]); ++m) {
        EnergyIndex index = index_from(work, modes[m], modes[m] == PACKED_HASH ? 2 * bins : bins);
        for (uint32_t nuc = 0; nuc < index.nuclides; ++nuc) {
            NuclideGridPoint *grid = work->data.nuclide_grid + (size_t)nuc * points;
            for (uint32_t i = 0; i < points; ++i) {
                double knot = grid[i].energy;
                const double queries[] = {nextafter(knot, -INFINITY), knot,
                                          nextafter(knot, INFINITY)};
                for (size_t q = 0; q < sizeof(queries) / sizeof(queries[0]); ++q) {
                    if (queries[q] < 0.0 || queries[q] > 1.0)
                        continue;
                    uint32_t expected = (uint32_t)grid_search_nuclide(points, queries[q],
                                                                     grid, 0, points - 1);
                    check_lookup(&index, grid, nuc, queries[q], expected, modes[m]);
                    ++checked;
                }
            }
        }
        free_index(&index);
    }
    return checked;
}

static void add_paths(PathCounts *counts, const Workload *work, Query query, int material)
{
    size_t row = (size_t)material * work->data.max_num_nucs;
    size_t bin_row = (size_t)query.bin * work->index.nuclides;
    for (int j = 0; j < work->data.num_nucs[material]; ++j) {
        uint64_t entry = work->index.bitmap[bin_row + work->data.mats[row + j]];
        uint32_t tag = (uint32_t)(entry >> 48);
        ++counts->queries;
        if (tag == UINT16_MAX) {
            ++counts->fallback;
        } else {
            counts->occupied += ((uint32_t)entry >> query.subcell) & 1;
            counts->duplicated_cell += tag == query.subcell + 1;
        }
    }
}

static void verify_workload(const char *size, const char *profile, bool grid_skew,
                            bool query_skew, uint32_t events)
{
    uint32_t points = 11303;
    uint32_t bitmap_bins = 4096;
    Workload base = {.input = {.nthreads = 1, .n_isotopes = !strcmp(size, "small") ? 68 : 355,
                               .n_gridpoints = points, .hash_bins = 10000,
                               .grid_type = grid_skew ? NUCLIDE : HASH}};
    base.data = grid_init_do_not_profile(base.input, 1);
    base.data.unionized_energy_array = NULL;
    if (grid_skew) {
        base.data.index_grid = NULL;
        for (int i = 0; i < base.data.length_nuclide_grid; ++i)
            base.data.nuclide_grid[i].energy = skew_energy(base.data.nuclide_grid[i].energy);
    }
    uint64_t checked_knots = query_skew ? 0 : check_grid_knots(&base, bitmap_bins);

    Workload packed = base;
    Workload narrow = base;
    Workload rank = base;
    Workload single = base;
    packed.index = index_from(&base, PACKED_HASH, 2 * bitmap_bins);
    narrow.index = index_from(&base, NARROW_HASH, 4 * bitmap_bins - 1);
    rank.index = index_from(&base, BITMAP_RANK, bitmap_bins);
    single.index = index_from(&base, BITMAP_SINGLE, bitmap_bins);
    PathCounts rank_paths = {0};
    PathCounts single_paths = {0};
    uint64_t seed = fast_forward_LCG(STARTING_SEED, 2 * UINT64_C(51000000));
    for (uint32_t i = 0; i < events; ++i) {
        double energy = LCG_random_double(&seed);
        int material = pick_mat(&seed);
        if (query_skew)
            energy = skew_energy(energy);

        double expected[5];
        double results[7][5];
        calculate(&base, energy, material, expected, NUCLIDE_SEARCH);
        calculate(&packed, energy, material, results[0], PACKED_HASH);
        calculate(&packed, energy, material, results[1], PACKED_BRANCHLESS);
        calculate(&rank, energy, material, results[2], BITMAP_RANK);
        calculate(&rank, energy, material, results[3], BITMAP_FUSED);
        calculate(&single, energy, material, results[4], BITMAP_SINGLE);
        calculate(&narrow, energy, material, results[5], NARROW_HASH);
        if (!grid_skew)
            calculate(&base, energy, material, results[6], OFFICIAL_HASH);
        for (int m = 0; m < (grid_skew ? 6 : 7); ++m) {
            if (memcmp(expected, results[m], sizeof(expected))) {
                fprintf(stderr, "Five-channel comparison failed: %s %s event=%u method_slot=%d\n",
                        size, profile, i, m);
                exit(EXIT_FAILURE);
            }
        }
        Query query = make_query(energy, bitmap_bins, BITMAP_SINGLE);
        add_paths(&rank_paths, &rank, query, material);
        add_paths(&single_paths, &single, query, material);
    }
    printf("workload,%s,%s,%u,%d,%llu\n", size, profile, events, grid_skew ? 6 : 7,
           (unsigned long long)checked_knots);
    const PathCounts counts[] = {rank_paths, single_paths};
    const Workload *modes[] = {&rank, &single};
    const char *names[] = {"rank", "single"};
    for (int m = 0; m < 2; ++m) {
        printf("paths,%s,%s,%s,%u,%llu,%llu,%llu,%llu,%zu,%zu\n",
               size, profile, names[m], bitmap_bins,
               (unsigned long long)counts[m].queries,
               (unsigned long long)counts[m].fallback,
               (unsigned long long)counts[m].occupied,
               (unsigned long long)counts[m].duplicated_cell,
               modes[m]->index.ambiguous_bins, modes[m]->index.single_duplicate_bins);
    }
    fflush(stdout);
    free_index(&packed.index);
    free_index(&narrow.index);
    free_index(&rank.index);
    free_index(&single.index);
    free(base.data.num_nucs);
    free(base.data.concs);
    free(base.data.mats);
    free(base.data.nuclide_grid);
    free(base.data.index_grid);
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "edges"))) {
        fprintf(stderr, "Usage: %s [edges]\n", argv[0]);
        return EXIT_FAILURE;
    }
    omp_set_num_threads(1);
    edge_cases();
    if (argc == 1) {
        const char *sizes[] = {"small", "large"};
        for (int i = 0; i < 2; ++i) {
            verify_workload(sizes[i], "uniform", false, false, 250000);
            verify_workload(sizes[i], "grid-skew", true, false, 100000);
            verify_workload(sizes[i], "joint-skew", true, true, 100000);
        }
    }
    return EXIT_SUCCESS;
}
