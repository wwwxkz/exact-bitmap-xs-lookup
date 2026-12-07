#include "workload.h"

typedef struct {
    const char *name;
    Mode mode;
    uint32_t bins;
    bool mapped;
} Configuration;

typedef struct {
    uint64_t total;
    uint64_t fallback;
} FallbackCounts;

static void require_extension(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "%s\n", message);
        exit(EXIT_FAILURE);
    }
}

static EnergyIndex make_index(const NuclideGridPoint *grid, uint32_t nuclides,
                              uint32_t points, Mode mode, uint32_t bins,
                              const CoordinateMap *map)
{
    EnergyIndex index;
    require_extension(build_mapped_index(&index, mode, bins, nuclides, points, grid, map),
                      "Could not allocate validation index");
    return index;
}

static void check_bracket(const EnergyIndex *index, const NuclideGridPoint *grid,
                          uint32_t nuc, double energy, uint32_t expected)
{
    Query query = make_query(map_coordinate(index->map, energy), index->bins, index->mode);
    uint32_t actual = indexed_bracket(index, grid, energy, query, nuc, index->mode);
    if (actual != expected) {
        fprintf(stderr, "Extension bracket mismatch: mode=%d b=%u map=%d nuc=%u E=%.17g expected=%u got=%u\n",
                index->mode, index->bins, index->map != NULL, nuc, energy, expected, actual);
        exit(EXIT_FAILURE);
    }
}

static void check_map_join(const CoordinateMap *map, double x)
{
    double before = x > 0 ? nextafter(x, 0.0) : x;
    double after = x < 1 ? nextafter(x, 1.0) : x;
    double values[] = {map_coordinate(map, before), map_coordinate(map, x),
                       map_coordinate(map, after)};
    require_extension(0 <= values[0] && values[0] <= values[1] &&
                      values[1] <= values[2] && values[2] <= 1,
                      "Invalid map value or loss of monotonicity at a boundary");
}

static void extension_edges(void)
{
    const Mode modes[] = {BITMAP_SINGLE, BITMAP_DOUBLE, BITMAP_COMPACT, BITMAP_MASK16,
                          PACKED_HASH, NARROW_HASH};
    const uint32_t bins[] = {1, 4, 17};
    const double energies[] = {
        0., 0x1p-1074, 0x1p-78, 0x1p-65, 0x1p-64, 0x1.0000000000001p-64,
        0.03125, 0.03125, 0.03126, 0.0390625, 0.125, 0.175, 0.2, 0.225, 0.25,
        0.3, 0.3625, 0.4375, 0.4375, 0.43751, 0.453125, 0.46875, 0.5625, 0.65,
        0.7, 0.734375, 0.75, 0.9, 0.95625, 0.972, 0.99, 1.
    };
    enum { EXAMPLE_POINTS = sizeof(energies) / sizeof(energies[0]) };
    NuclideGridPoint example[EXAMPLE_POINTS * 2];
    for (int i = 0; i < EXAMPLE_POINTS; ++i) {
        example[i].energy = energies[i];
        example[i + EXAMPLE_POINTS].energy = (double)i / (EXAMPLE_POINTS - 1);
    }
    CoordinateMap map;
    fit_coordinate_map(&map, example, EXAMPLE_POINTS * 2);
    for (uint32_t i = 0; i <= MAP_UNIFORM; ++i)
        check_map_join(&map, (double)i / MAP_UNIFORM);
    for (uint32_t i = 0; i <= MAP_LOG_SEGMENTS; ++i) {
        uint64_t bits = (uint64_t)(MAP_LOG_MIN + i) << MAP_SHIFT;
        double x;
        memcpy(&x, &bits, sizeof(x));
        check_map_join(&map, x);
    }

    uint64_t tests = 0;
    for (size_t i = 0; i < sizeof(modes) / sizeof(modes[0]); ++i) {
        for (size_t j = 0; j < sizeof(bins) / sizeof(bins[0]); ++j) {
            for (int mapped = 0; mapped <= 1; ++mapped) {
                EnergyIndex index = make_index(example, 2, EXAMPLE_POINTS, modes[i], bins[j],
                                               mapped ? &map : NULL);
                uint32_t cells = bins[j] * cells_per_bin(modes[i]);
                for (uint32_t nuc = 0; nuc < 2; ++nuc) {
                    const NuclideGridPoint *grid = example + nuc * EXAMPLE_POINTS;
                    for (uint32_t k = 0; k <= cells + EXAMPLE_POINTS; ++k) {
                        double x = k <= cells ? (double)k / cells : grid[k - cells - 1].energy;
                        const double queries[] = {nextafter(x, -INFINITY), x, nextafter(x, INFINITY)};
                        for (size_t q = 0; q < sizeof(queries) / sizeof(queries[0]); ++q) {
                            double energy = queries[q];
                            if (energy < 0 || energy > 1)
                                continue;
                            uint32_t rank = 0;
                            while (rank < EXAMPLE_POINTS && grid[rank].energy <= energy)
                                ++rank;
                            check_bracket(&index, grid, nuc, energy, bracket(rank, EXAMPLE_POINTS));
                            ++tests;
                        }
                    }
                }
                free_index(&index);
            }
        }
    }

    NuclideGridPoint *max_grid = malloc(UINT16_MAX * sizeof(*max_grid));
    require_extension(max_grid != NULL, "Could not allocate the rank-capacity grid");
    for (uint32_t i = 0; i < UINT16_MAX; ++i)
        max_grid[i].energy = (double)i / (UINT16_MAX - 1);
    for (size_t i = 0; i < sizeof(modes) / sizeof(modes[0]); ++i) {
        EnergyIndex index = make_index(max_grid, 1, UINT16_MAX, modes[i], 1, NULL);
        for (uint32_t k = 0; k < UINT16_MAX; ++k) {
            check_bracket(&index, max_grid, 0, max_grid[k].energy, bracket(k + 1, UINT16_MAX));
            ++tests;
        }
        free_index(&index);
    }
    free(max_grid);
    printf("extension_edges,%llu,%u\n", (unsigned long long)tests,
           MAP_UNIFORM + MAP_LOG_SEGMENTS + 2);
}

static void count_fallback(const Workload *work, double energy, int material,
                           FallbackCounts *counts)
{
    const EnergyIndex *index = &work->index;
    Query query = make_query(map_coordinate(index->map, energy), index->bins, index->mode);
    size_t row = (size_t)query.bin * index->nuclides;
    const int *nuclides = work->data.mats + material * work->data.max_num_nucs;
    for (int i = 0; i < work->data.num_nucs[material]; ++i) {
        size_t slot = row + nuclides[i];
        if (is_compact_bitmap(index->mode))
            counts->fallback += (index->bounds[slot] >> 16) == UINT16_MAX;
        else
            counts->fallback += (index->bitmap[slot] >> 48) == UINT16_MAX;
        ++counts->total;
    }
}

static void verify_profile(const char *size, const char *profile)
{
    const Configuration configs[] = {
        {"single", BITMAP_SINGLE, 4096, false},
        {"narrow", NARROW_HASH, 16383, false},
        {"single", BITMAP_SINGLE, 4096, true},
        {"narrow", NARROW_HASH, 16383, true},
        {"compact", BITMAP_COMPACT, 8191, true},
        {"compact", BITMAP_COMPACT, 4095, true},
        {"double", BITMAP_DOUBLE, 4096, true},
        {"mask16", BITMAP_MASK16, 8191, false},
        {"compact", BITMAP_COMPACT, 8191, false},
        {"compact", BITMAP_COMPACT, 4095, false},
        {"narrow", NARROW_HASH, 8191, true},
        {"narrow", NARROW_HASH, 8191, false}
    };
    const uint32_t points = 11303;
    const uint32_t events = 60000;
    const uint32_t nuclides = !strcmp(size, "small") ? 68 : 355;
    Workload base = {.input = {.nthreads = 1, .n_isotopes = nuclides,
                               .n_gridpoints = points, .grid_type = NUCLIDE}};
    base.data = grid_init_do_not_profile(base.input, 1);
    base.data.unionized_energy_array = NULL;
    base.data.index_grid = NULL;
    require_extension(configure_profile(&base, profile), "Unknown verification profile");
    CoordinateMap map;
    fit_coordinate_map(&map, base.data.nuclide_grid, base.data.length_nuclide_grid);

    double (*expected)[5] = malloc(events * sizeof(*expected));
    require_extension(expected != NULL, "Could not allocate the reference results");
    uint64_t initial_seed = fast_forward_LCG(STARTING_SEED, 2 * UINT64_C(260000000));
    uint64_t seed = initial_seed;
    for (uint32_t i = 0; i < events; ++i) {
        double energy = query_energy(&base, LCG_random_double(&seed));
        calculate(&base, energy, pick_mat(&seed), expected[i], NUCLIDE_SEARCH);
    }

    uint64_t knot_tests = 0;
    for (size_t m = 0; m < sizeof(configs) / sizeof(configs[0]); ++m) {
        Configuration config = configs[m];
        Workload candidate = base;
        candidate.index = make_index(base.data.nuclide_grid, nuclides, points, config.mode,
                                     config.bins, config.mapped ? &map : NULL);
        // Spread representative nuclides across the material list and include
        // each possible grid distribution in the heterogeneous profiles.
        const uint32_t samples[] = {0, 1, 2, 3, nuclides / 2, nuclides - 1};
        for (size_t sample = 0; sample < sizeof(samples) / sizeof(samples[0]); ++sample) {
            uint32_t nuc = samples[sample];
            NuclideGridPoint *grid = base.data.nuclide_grid + (size_t)nuc * points;
            for (uint32_t k = 0; k < points; ++k) {
                double x = grid[k].energy;
                const double queries[] = {nextafter(x, -INFINITY), x, nextafter(x, INFINITY)};
                for (size_t q = 0; q < sizeof(queries) / sizeof(queries[0]); ++q) {
                    double energy = queries[q];
                    if (energy < 0 || energy > 1)
                        continue;
                    uint32_t ref = (uint32_t)grid_search_nuclide(points, energy, grid, 0, points - 1);
                    check_bracket(&candidate.index, grid, nuc, energy, ref);
                    ++knot_tests;
                }
            }
        }

        FallbackCounts counts = {0};
        seed = initial_seed;
        for (uint32_t i = 0; i < events; ++i) {
            double energy = query_energy(&base, LCG_random_double(&seed));
            int material = pick_mat(&seed);
            double actual[5];
            calculate(&candidate, energy, material, actual, config.mode);
            if (memcmp(actual, expected[i], sizeof(actual))) {
                fprintf(stderr, "Extension output mismatch for %s/%s %s %u %d event=%u\n",
                        size, profile, config.name, config.bins, config.mapped, i);
                exit(EXIT_FAILURE);
            }
            if (is_bitmap(config.mode) || is_compact_bitmap(config.mode))
                count_fallback(&candidate, energy, material, &counts);
        }
        if (counts.total)
            printf("extension_paths,%s,%s,%s,%u,%s,%llu,%llu\n", size, profile, config.name,
                   config.bins, config.mapped ? "cdf" : "id",
                   (unsigned long long)counts.total, (unsigned long long)counts.fallback);
        free_index(&candidate.index);
    }
    printf("extension_workload,%s,%s,%u,%zu,%llu\n", size, profile, events,
           sizeof(configs) / sizeof(configs[0]), (unsigned long long)knot_tests);
    fflush(stdout);
    free(expected);
    free(base.data.nuclide_grid);
    free(base.data.concs);
    free(base.data.num_nucs);
    free(base.data.mats);
}

int main(int argc, char **argv)
{
    const char *sizes[] = {"small", "large"};
    const char *profiles[] = {"uniform", "grid-skew", "joint-skew", "joint-hotspot",
                              "mixed-hotspot", "two-hotspots"};
    omp_set_num_threads(1);
    if (argc == 2 && !strcmp(argv[1], "edges")) {
        extension_edges();
        return EXIT_SUCCESS;
    }
    if (argc == 3 && (!strcmp(argv[1], "small") || !strcmp(argv[1], "large"))) {
        verify_profile(argv[1], argv[2]);
        return EXIT_SUCCESS;
    }
    if (argc != 1) {
        fprintf(stderr, "Usage: %s [edges | small|large PROFILE]\n", argv[0]);
        return EXIT_FAILURE;
    }
    extension_edges();
    for (size_t p = 0; p < sizeof(profiles) / sizeof(profiles[0]); ++p)
        for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); ++s)
            verify_profile(sizes[s], profiles[p]);
    return EXIT_SUCCESS;
}
