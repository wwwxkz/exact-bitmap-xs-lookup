#include "anchored_index.h"

#define NUC_MAX 64

static const double QUERY_MIN = 1e-5;
static const double QUERY_MAX = 2e7;
static const uint32_t BASELINE_BINS = 8000;
static const char *layout_names[] = {"bounds32", "anchored16", "anchored_bitmap", "bitmap64",
                                     "mixed16", "mixed_bitmap"};

typedef struct {
    GridView grids[NUC_MAX];
    uint32_t nuclides, long_grids;
    size_t points;
    double log_scale;
    CoordinateMap fit;
    double fit_seconds;
} Panel;

typedef struct {
    uint32_t layout, mapped, bins;
} Configuration;

static void require(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "%s\n", message);
        exit(EXIT_FAILURE);
    }
}

static double now(clockid_t clock_id)
{
    struct timespec time;
    require(clock_gettime(clock_id, &time) == 0, "Cannot read timer");
    return (double)time.tv_sec + (double)time.tv_nsec * 1e-9;
}

static void read_panel(Panel *panel, const char *path)
{
    FILE *file = fopen(path, "rb");
    require(file != NULL, "Cannot open the axis file");
    char magic[8];
    require(fread(magic, 1, sizeof(magic), file) == sizeof(magic) &&
            memcmp(magic, "XSGRID1", sizeof(magic)) == 0 &&
            fread(&panel->nuclides, sizeof(panel->nuclides), 1, file) == 1 &&
            panel->nuclides > 0 && panel->nuclides <= NUC_MAX, "Unrecognized axis file");
    for (uint32_t n = 0; n < panel->nuclides; ++n) {
        uint32_t count;
        require(fread(&count, sizeof(count), 1, file) == 1 && count >= 2 &&
                count <= UINT32_C(100000000), "Invalid axis length");
        NuclideGridPoint *grid = malloc((size_t)count * sizeof(*grid));
        require(grid != NULL, "Could not allocate the real grid");
        uint64_t seed = n + 42;
        for (uint32_t i = 0; i < count; ++i) {
            double e;
            require(fread(&e, sizeof(e), 1, file) == 1 && e > 0 && isfinite(e) &&
                    (i == 0 || grid[i - 1].energy <= e), "Invalid energy axis");
            grid[i] = (NuclideGridPoint){
                .energy = e,
                .total_xs = LCG_random_double(&seed),
                .elastic_xs = LCG_random_double(&seed),
                .absorbtion_xs = LCG_random_double(&seed),
                .fission_xs = LCG_random_double(&seed),
                .nu_fission_xs = LCG_random_double(&seed),
            };
        }
        panel->grids[n] = (GridView){grid, count};
        panel->points += count;
        panel->long_grids += count > UINT16_MAX;
    }
    require(fgetc(file) == EOF && !ferror(file), "Unexpected trailing axis data");
    fclose(file);
    panel->log_scale = 1.0 / log(QUERY_MAX / QUERY_MIN);
    double start = now(CLOCK_PROCESS_CPUTIME_ID);
    size_t histogram[MAP_SLOTS] = {0};
    for (uint32_t n = 0; n < panel->nuclides; ++n) {
        GridView view = panel->grids[n];
        for (uint32_t i = 0; i < view.count; ++i) {
            double e = view.grid[i].energy;
            if (e >= QUERY_MIN && e <= QUERY_MAX)
                ++histogram[map_slot(log_coordinate(e, QUERY_MIN, panel->log_scale))];
        }
    }
    size_t fitted = 0;
    for (int i = 0; i < MAP_SLOTS; ++i)
        fitted += histogram[i];
    require(fitted > 0, "The panel does not cover the query window");
    fit_coordinate_histogram(&panel->fit, histogram, fitted);
    panel->fit_seconds = now(CLOCK_PROCESS_CPUTIME_ID) - start;
}

static Configuration config(const Panel *panel, const char *layout_name, const char *map_name,
                            uint32_t budget_percent)
{
    uint32_t layout = 0;
    while (layout < sizeof(layout_names) / sizeof(layout_names[0]) &&
           strcmp(layout_name, layout_names[layout]))
        ++layout;
    require(layout < sizeof(layout_names) / sizeof(layout_names[0]), "Unknown layout");
    bool mapped = !strcmp(map_name, "cdf");
    require(mapped || !strcmp(map_name, "log"), "Unknown map");
    size_t budget = directory_bytes(GLOBAL_BOUNDS, BASELINE_BINS, panel->nuclides, panel->long_grids) *
                    budget_percent / 100;
    size_t map_bytes = mapped ? sizeof(panel->fit) : 0;
    uint32_t bins = 1;
    require(directory_bytes(layout, bins, panel->nuclides, panel->long_grids) + map_bytes <= budget,
            "No space for the selected directory and map");
    while (directory_bytes(layout, bins + 1, panel->nuclides, panel->long_grids) + map_bytes <= budget)
        ++bins;
    return (Configuration){layout, mapped, bins};
}

static double log_sample(double low, double high, double u)
{
    return low * exp(u * log(high / low));
}

static void fill_queries(double *energies, uint32_t count, uint64_t offset, const char *profile)
{
    uint64_t seed = fast_forward_LCG(112358, 2 * offset);
    for (uint32_t i = 0; i < count; ++i) {
        double draw = LCG_random_double(&seed);
        double u = LCG_random_double(&seed);
        if (!strcmp(profile, "log-uniform")) {
            energies[i] = log_sample(QUERY_MIN, QUERY_MAX, u);
        } else if (!strcmp(profile, "bands")) {
            energies[i] = draw < 0.2 ? log_sample(0.01, 0.5, u)
                         : draw < 0.7 ? log_sample(0.5, 1e5, u)
                                      : log_sample(1e5, QUERY_MAX, u);
        } else {
            energies[i] = log_sample(2e3, 2e6, u);
        }
    }
}

static inline void sum_point(const NuclideGridPoint *low, double energy, double value[5],
                             double weight)
{
    const NuclideGridPoint *high = low + 1;
    double width = high->energy - low->energy;
    double f = width > 0 ? (high->energy - energy) / width : 0;
    const double below[] = {low->total_xs, low->elastic_xs, low->absorbtion_xs,
                            low->fission_xs, low->nu_fission_xs};
    const double above[] = {high->total_xs, high->elastic_xs, high->absorbtion_xs,
                            high->fission_xs, high->nu_fission_xs};
    for (int k = 0; k < 5; ++k)
        value[k] += (above[k] - f * (above[k] - below[k])) * weight;
}

static inline __attribute__((always_inline)) void
macroscopic(const Panel *panel, const AnchoredIndex *idx, const CoordinateMap *map,
            double energy, Layout layout, double value[5])
{
    Query q = {0};
    if (idx) {
        double x = log_coordinate(energy, QUERY_MIN, panel->log_scale);
        q = anchored_query(map_coordinate(map, x), idx->bins, layout);
    }
    for (int k = 0; k < 5; ++k)
        value[k] = 0;
    for (uint32_t n = 0; n < panel->nuclides; ++n) {
        GridView v = panel->grids[n];
        uint32_t rank = idx ? lookup_rank(idx, v, n, energy, q, layout)
                            : upper_bound_rank(v.grid, energy, 0, v.count);
        sum_point(v.grid + bracket(rank, v.count), energy, value, 1.0 / (n + 1));
    }
}

static inline __attribute__((always_inline)) uint64_t
run(const Panel *panel, const AnchoredIndex *idx, const CoordinateMap *map,
    const double *queries, uint32_t count, Layout layout)
{
    uint64_t checksum = 0;
    for (uint32_t i = 0; i < count; ++i) {
        double value[5];
        macroscopic(panel, idx, map, queries[i], layout, value);
        uint32_t win = 0;
        for (uint32_t k = 1; k < 5; ++k)
            if (value[k] > value[win])
                win = k;
        checksum += 1 + win;
    }
    return checksum;
}

static uint64_t run_mode(const Panel *panel, const AnchoredIndex *idx, const CoordinateMap *map,
                         const double *queries, uint32_t count, Layout layout)
{
    switch (layout) {
        case GLOBAL_BOUNDS: return run(panel, idx, map, queries, count, GLOBAL_BOUNDS);
        case TILE_BOUNDS: return run(panel, idx, map, queries, count, TILE_BOUNDS);
        case TILE_BITMAP: return run(panel, idx, map, queries, count, TILE_BITMAP);
        case GLOBAL_BITMAP: return run(panel, idx, map, queries, count, GLOBAL_BITMAP);
        case MIXED_BOUNDS: return run(panel, idx, map, queries, count, MIXED_BOUNDS);
        case MIXED_BITMAP: return run(panel, idx, map, queries, count, MIXED_BITMAP);
    }
    abort();
}

static void check_grid(const Panel *panel, const AnchoredIndex *idx, const CoordinateMap *map,
                       uint32_t nuc, Layout layout, uint64_t *comparisons)
{
    GridView view = panel->grids[nuc];
    for (uint32_t i = 0; i < view.count; ++i) {
        double e = view.grid[i].energy;
        const double probes[] = {nextafter(e, 0), e, nextafter(e, INFINITY)};
        for (int q = 0; q < 3; ++q) {
            double x = log_coordinate(probes[q], QUERY_MIN, panel->log_scale);
            Query query = anchored_query(map_coordinate(map, x), idx->bins, layout);
            require(lookup_rank(idx, view, nuc, probes[q], query, layout) ==
                    upper_bound_rank(view.grid, probes[q], 0, view.count),
                    "Indexed rank differs from a full search");
            ++*comparisons;
        }
    }
}

static void path_counts(const Panel *panel, const AnchoredIndex *idx, const CoordinateMap *map,
                        double energy, Layout layout, uint64_t *fallback, uint64_t *escape)
{
    Query q = anchored_query(map_coordinate(map, log_coordinate(energy, QUERY_MIN, panel->log_scale)),
                             idx->bins, layout);
    size_t row = (size_t)q.bin * panel->nuclides;
    for (uint32_t n = 0; n < panel->nuclides; ++n) {
        bool anchored = !is_mixed(layout) || panel->grids[n].count > UINT16_MAX;
        if (layout == TILE_BITMAP || layout == MIXED_BITMAP) {
            uint32_t word = idx->words[row + n];
            bool escaped = anchored && (uint16_t)word == OFFSET_ESCAPE;
            *escape += escaped;
            *fallback += escaped || word >> 16 == UINT16_MAX;
        } else if (layout == GLOBAL_BITMAP) {
            *fallback += idx->wide[row + n] >> 58 == 63;
        } else {
            *fallback += 1;
            if (layout == TILE_BOUNDS || (layout == MIXED_BOUNDS && anchored))
                *escape += idx->offsets[row + n] == OFFSET_ESCAPE;
        }
    }
}

static void measure(const Panel *panel, Configuration c, const char *profile,
                    uint32_t count, uint32_t warmup, uint64_t offset, bool verify)
{
    const CoordinateMap *map = c.mapped ? &panel->fit : NULL;
    size_t total = (size_t)count + warmup;
    require(total <= UINT32_MAX, "Too many queries");
    double *queries = malloc(total * sizeof(*queries));
    require(queries != NULL, "Cannot allocate queries");
    fill_queries(queries, (uint32_t)total, offset, profile);
    AnchoredIndex index;
    double setup = now(CLOCK_PROCESS_CPUTIME_ID);
    require(build_directory(&index, c.layout, c.bins, panel->nuclides, panel->grids,
                            QUERY_MIN, panel->log_scale, map), "Directory build failed");
    setup = now(CLOCK_PROCESS_CPUTIME_ID) - setup + (map ? panel->fit_seconds : 0);
    if (verify) {
        uint64_t checks = 0, fallback = 0, escape = 0;
        for (uint32_t n = 0; n < panel->nuclides; ++n)
            check_grid(panel, &index, map, n, c.layout, &checks);
        for (uint32_t i = 0; i < count; ++i) {
            double actual[5], reference[5];
            macroscopic(panel, &index, map, queries[i], c.layout, actual);
            macroscopic(panel, NULL, NULL, queries[i], GLOBAL_BOUNDS, reference);
            require(memcmp(actual, reference, sizeof(actual)) == 0, "Channel bitwise mismatch");
            path_counts(panel, &index, map, queries[i], c.layout, &fallback, &escape);
        }
        printf("%s,%s,%s,%llu,%u,%llu,%llu,%llu\n", profile, layout_names[c.layout],
               map ? "cdf" : "log", (unsigned long long)checks, count,
               (unsigned long long)((uint64_t)count * panel->nuclides),
               (unsigned long long)fallback, (unsigned long long)escape);
    } else {
        uint64_t warm = run_mode(panel, &index, map, queries + count, warmup, c.layout);
        double cpu = now(CLOCK_PROCESS_CPUTIME_ID), wall = now(CLOCK_MONOTONIC);
        uint64_t checksum = run_mode(panel, &index, map, queries, count, c.layout);
        wall = now(CLOCK_MONOTONIC) - wall;
        cpu = now(CLOCK_PROCESS_CPUTIME_ID) - cpu;
        printf("%u,%zu,%zu,%.9f,%.9f,%.9f,%llu,%llu,%zu,%zu\n", c.bins,
               index.bytes, map ? sizeof(*map) : 0, wall, cpu, setup,
               (unsigned long long)checksum, (unsigned long long)warm,
               index.collision_bins, index.escape_bins);
    }
    fflush(stdout);
    free_directory(&index);
    free(queries);
}

static void check_overflow(void)
{
    const uint32_t count = 200000;
    NuclideGridPoint *points = calloc(count, sizeof(*points));
    require(points != NULL, "Could not allocate the test grid");
    for (uint32_t i = 0; i + 1 < count; ++i)
        points[i].energy = 0.02 + 0.00001 * (double)i / count;
    points[count - 1].energy = 0.5;
    Panel panel = {.grids = {{points, count}}, .nuclides = 1,
                   .log_scale = 1.0 / log(QUERY_MAX / QUERY_MIN)};
    const Layout modes[] = {TILE_BOUNDS, TILE_BITMAP, MIXED_BOUNDS, MIXED_BITMAP};
    for (size_t m = 0; m < sizeof(modes) / sizeof(modes[0]); ++m) {
        Layout mode = modes[m];
        AnchoredIndex index;
        require(build_directory(&index, mode, 64, 1, panel.grids,
                                QUERY_MIN, panel.log_scale, NULL), "Overflow-grid build failed");
        require(index.escape_bins != 0, "Overflow sentinel not exercised");
        for (uint32_t i = 0; i <= 64; ++i) {
            double e = log_sample(QUERY_MIN, QUERY_MAX, (double)i / 64);
            Query q = anchored_query(log_coordinate(e, QUERY_MIN, panel.log_scale), 64, mode);
            require(lookup_rank(&index, panel.grids[0], 0, e, q, mode) ==
                    upper_bound_rank(points, e, 0, count), "Overflow escape failed at boundary");
        }
        uint64_t checks = 0;
        check_grid(&panel, &index, NULL, 0, mode, &checks);
        printf("overflow,%s,%llu,%zu\n", layout_names[mode],
               (unsigned long long)(checks + 65), index.escape_bins);
        free_directory(&index);
    }
    panel.grids[0].count = UINT16_MAX;
    AnchoredIndex index;
    require(build_directory(&index, MIXED_BITMAP, 64, 1, panel.grids,
                            QUERY_MIN, panel.log_scale, NULL), "Short grid build failed");
    require(!index.anchors && directory_bytes(MIXED_BITMAP, 64, 1, 0) == index.bytes,
            "Short grid allocated anchors");
    Query terminal = anchored_query(1, 64, MIXED_BITMAP);
    require(lookup_rank(&index, panel.grids[0], 0, QUERY_MAX, terminal, MIXED_BITMAP) == UINT16_MAX,
            "The terminal absolute short rank was confused with an escape");
    free_directory(&index);
    free(points);
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "overflow")) {
        check_overflow();
        return 0;
    }
    require(argc == 4 && (!strcmp(argv[1], "batch") || !strcmp(argv[1], "verify")),
            "Usage: real_bench batch|verify AXES log-uniform|bands|midrange");
    const char *profile = argv[3];
    require(!strcmp(profile, "log-uniform") || !strcmp(profile, "bands") ||
            !strcmp(profile, "midrange"), "Unknown query profile");
    bool verify = !strcmp(argv[1], "verify");
    Panel panel = {0};
    read_panel(&panel, argv[2]);
    char line[160];
    while (fgets(line, sizeof(line), stdin)) {
        char layout[32], map[16], extra;
        unsigned budget, count, warmup;
        unsigned long long offset;
        require(sscanf(line, "%31s %15s %u %u %u %llu %c", layout, map, &budget, &count, &warmup,
                       &offset, &extra) == 6 && (budget == 50 || budget == 100) &&
                count > 0 && count <= 10000000 &&
                warmup <= 10000000 && offset < UINT64_MAX / 2, "Invalid trial command");
        measure(&panel, config(&panel, layout, map, budget), profile, count, warmup, offset, verify);
    }
    for (uint32_t i = 0; i < panel.nuclides; ++i)
        free((void *)panel.grids[i].grid);
    return 0;
}
