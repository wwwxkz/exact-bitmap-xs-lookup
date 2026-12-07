#include "workload.h"
#include <sys/resource.h>

static double now(clockid_t clock_id)
{
    struct timespec time;
    if (clock_gettime(clock_id, &time) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (double)time.tv_sec + (double)time.tv_nsec * 1e-9;
}

// Two contiguous LCG draws per event give the same stream as the upstream
// serial event loop's independently fast-forwarded draws.
static inline __attribute__((always_inline)) uint64_t
run(const Workload *work, uint64_t offset, uint32_t lookups, Mode mode)
{
    uint64_t seed = fast_forward_LCG(STARTING_SEED, 2 * offset);
    uint64_t checksum = 0;
    for (uint32_t i = 0; i < lookups; ++i) {
        double energy = query_energy(work, LCG_random_double(&seed));
        int material = pick_mat(&seed);
        double output[5];
        calculate(work, energy, material, output, mode);
        double maximum = -1.0;
        unsigned winner = 0;
        for (unsigned channel = 0; channel < 5; ++channel) {
            if (output[channel] > maximum) {
                maximum = output[channel];
                winner = channel;
            }
        }
        checksum += winner + 1;
    }
    return checksum;
}

static uint64_t run_mode(const Workload *work, uint64_t offset, uint32_t lookups)
{
    switch (work->index.mode) {
        case NUCLIDE_SEARCH:    return run(work, offset, lookups, NUCLIDE_SEARCH);
        case OFFICIAL_HASH:     return run(work, offset, lookups, OFFICIAL_HASH);
        case PACKED_HASH:       return run(work, offset, lookups, PACKED_HASH);
        case PACKED_BRANCHLESS: return run(work, offset, lookups, PACKED_BRANCHLESS);
        case BITMAP_RANK:       return run(work, offset, lookups, BITMAP_RANK);
        case BITMAP_FUSED:      return run(work, offset, lookups, BITMAP_FUSED);
        case BITMAP_SINGLE:     return run(work, offset, lookups, BITMAP_SINGLE);
        case UNIONIZED_SEARCH:  return run(work, offset, lookups, UNIONIZED_SEARCH);
        case NARROW_HASH:       return run(work, offset, lookups, NARROW_HASH);
        case BITMAP_DOUBLE:     return run(work, offset, lookups, BITMAP_DOUBLE);
        case BITMAP_COMPACT:    return run(work, offset, lookups, BITMAP_COMPACT);
        case BITMAP_MASK16:     return run(work, offset, lookups, BITMAP_MASK16);
    }
    abort();
}

static Mode parse_mode(const char *argument)
{
    const char *names[] = {"nuclide", "official", "packed", "branchless",
                           "rank", "fused", "single", "union", "narrow", "double",
                           "compact", "mask16"};
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i)
        if (!strcmp(argument, names[i]))
            return (Mode)i;
    fprintf(stderr, "Unknown method: %s\n", argument);
    exit(EXIT_FAILURE);
}

static uint32_t parse_count(const char *argument, uint32_t minimum, uint32_t maximum)
{
    char *end;
    unsigned long long count = strtoull(argument, &end, 10);
    if (*argument < '0' || *argument > '9' || *end || count < minimum || count > maximum) {
        fprintf(stderr, "Invalid count: %s\n", argument);
        exit(EXIT_FAILURE);
    }
    return (uint32_t)count;
}

static bool custom_method(Mode mode)
{
    return mode == PACKED_HASH || mode == PACKED_BRANCHLESS ||
           mode == NARROW_HASH || is_bitmap(mode) || is_compact_bitmap(mode);
}

static bool init_workload(Workload *work, const char *size, const char *profile,
                          uint32_t points, Mode mode, uint32_t bins)
{
    if ((strcmp(size, "small") && strcmp(size, "large")) ||
        !configure_profile(work, profile) ||
        (strcmp(profile, "uniform") && (mode == OFFICIAL_HASH || mode == UNIONIZED_SEARCH))) {
        fprintf(stderr, "Unsupported size or distribution for this method: %s %s\n",
                size, profile);
        return false;
    }
    work->input = (Inputs){
        .nthreads = 1, .n_isotopes = !strcmp(size, "small") ? 68 : 355,
        .n_gridpoints = points, .hash_bins = bins, .grid_type = NUCLIDE
    };
    if (mode == OFFICIAL_HASH)
        work->input.grid_type = HASH;
    if (mode == UNIONIZED_SEARCH)
        work->input.grid_type = UNIONIZED;

    if (mode == UNIONIZED_SEARCH) {
        size_t nuclides = work->input.n_isotopes;
        size_t bytes = nuclides * points * (nuclides * sizeof(int) + sizeof(double));
        if (bytes > 256 * 1024 * 1024) {
            fprintf(stderr, "Unionized index needs %zu bytes, above this harness's 256 MiB limit\n", bytes);
            return false;
        }
    }

    work->data = grid_init_do_not_profile(work->input, 1);
    if (work->input.grid_type != UNIONIZED)
        work->data.unionized_energy_array = NULL;
    if (work->input.grid_type == NUCLIDE)
        work->data.index_grid = NULL;
    return configure_profile(work, profile);
}

static void free_workload(Workload *work)
{
    free(work->data.num_nucs);
    free(work->data.concs);
    free(work->data.mats);
    free(work->data.nuclide_grid);
    free(work->data.unionized_energy_array);
    free(work->data.index_grid);
}

static bool measure(Workload *work, Mode mode, uint32_t bins, const CoordinateMap *map,
                    uint32_t lookups, uint32_t warmup, uint32_t offset,
                    clockid_t prep_clock, double dataset_setup, double map_setup)
{
    bool custom_index = custom_method(mode);
    double start_build = now(prep_clock);
    if (custom_index) {
        if (!build_mapped_index(&work->index, mode, bins, work->input.n_isotopes,
                               work->input.n_gridpoints, work->data.nuclide_grid, map)) {
            fprintf(stderr, "Could not allocate or construct the energy index\n");
            return false;
        }
    } else {
        work->index.mode = mode;
        work->index.bytes = work->data.length_index_grid * sizeof(int) +
                            work->data.length_unionized_energy_array * sizeof(double);
    }
    double build_time = custom_index ? map_setup + now(prep_clock) - start_build : 0;

    uint64_t warmup_checksum = run_mode(work, (uint64_t)offset + lookups, warmup);
    double cpu_start = now(CLOCK_PROCESS_CPUTIME_ID);
    double start = now(CLOCK_MONOTONIC);
    uint64_t checksum = run_mode(work, offset, lookups);
    double elapsed = now(CLOCK_MONOTONIC) - start;
    double cpu_elapsed = now(CLOCK_PROCESS_CPUTIME_ID) - cpu_start;
    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) != 0) {
        perror("getrusage");
        free_index(&work->index);
        return false;
    }
    printf("%.9f,%llu,%llu,%zu,%zu,%zu,%zu,%.9f,%.9f,%.9f,%ld\n",
           elapsed, (unsigned long long)checksum, (unsigned long long)warmup_checksum,
           work->index.bytes + (map ? sizeof(*map) : 0), work->index.ambiguous_bins,
           work->index.single_duplicate_bins,
           (size_t)work->data.length_nuclide_grid * sizeof(NuclideGridPoint),
           dataset_setup + build_time, build_time,
           cpu_elapsed, usage.ru_maxrss);
    fflush(stdout);
    free_index(&work->index);
    return true;
}

// Keep the immutable grid resident across paired blocks. Each command still
// constructs and releases just one directory and runs its own warmup.
static int run_batch(const char *size, const char *profile, uint32_t points)
{
    Workload work = {0};
    const clockid_t prep_clock = CLOCK_PROCESS_CPUTIME_ID;
    double start = now(prep_clock);
    if (!init_workload(&work, size, profile, points, NUCLIDE_SEARCH, 1))
        return EXIT_FAILURE;
    double dataset_setup = now(prep_clock) - start;

    CoordinateMap map;
    bool map_ready = false;
    double map_setup = 0;
    char line[256];
    int status = EXIT_SUCCESS;
    while (fgets(line, sizeof(line), stdin)) {
        char method[32], bins[32], events[32], warmup[32], offset[32], mapping[32], extra;
        if (sscanf(line, "%31s %31s %31s %31s %31s %31s %c",
                   method, bins, events, warmup, offset, mapping, &extra) != 6) {
            fprintf(stderr, "Expected METHOD BINS LOOKUPS WARMUP OFFSET id|cdf\n");
            status = EXIT_FAILURE;
            break;
        }
        Mode mode = parse_mode(method);
        bool mapped = !strcmp(mapping, "cdf");
        if (!custom_method(mode) || (!mapped && strcmp(mapping, "id"))) {
            fprintf(stderr, "Unsupported batch method or mapping: %s %s\n", method, mapping);
            status = EXIT_FAILURE;
            break;
        }
        if (mapped && !map_ready) {
            start = now(prep_clock);
            fit_coordinate_map(&map, work.data.nuclide_grid, work.data.length_nuclide_grid);
            map_setup = now(prep_clock) - start;
            map_ready = true;
        }
        if (!measure(&work, mode, parse_count(bins, 1, 131072), mapped ? &map : NULL,
                     parse_count(events, 1, UINT32_MAX), parse_count(warmup, 0, UINT32_MAX),
                     parse_count(offset, 0, UINT32_MAX), prep_clock,
                     dataset_setup, mapped ? map_setup : 0)) {
            status = EXIT_FAILURE;
            break;
        }
    }
    free_workload(&work);
    return status;
}

int main(int argc, char **argv)
{
    omp_set_num_threads(1);
    if (argc == 5 && !strcmp(argv[1], "--batch"))
        return run_batch(argv[2], argv[3], parse_count(argv[4], 2, UINT16_MAX));

    if (argc != 9 && argc != 10) {
        fprintf(stderr, "Usage: %s small|large METHOD BINS POINTS LOOKUPS WARMUP OFFSET PROFILE [cdf]\n"
                        "       %s --batch small|large PROFILE POINTS\n", argv[0], argv[0]);
        return EXIT_FAILURE;
    }
    Mode mode = parse_mode(argv[2]);
    uint32_t bins = parse_count(argv[3], 1, 131072);
    uint32_t points = parse_count(argv[4], 2, UINT16_MAX);
    uint32_t lookups = parse_count(argv[5], 1, UINT32_MAX);
    uint32_t warmup = parse_count(argv[6], 0, UINT32_MAX);
    uint32_t offset = parse_count(argv[7], 0, UINT32_MAX);
    bool mapped = argc == 10;
    if (mapped && (strcmp(argv[9], "cdf") || !custom_method(mode))) {
        fprintf(stderr, "The cdf mapping requires a custom method\n");
        return EXIT_FAILURE;
    }
    Workload work = {0};
    const clockid_t prep_clock = CLOCK_MONOTONIC;
    double start = now(prep_clock);
    if (!init_workload(&work, argv[1], argv[8], points, mode, bins))
        return EXIT_FAILURE;
    double dataset_setup = now(prep_clock) - start;

    CoordinateMap map;
    double map_setup = 0;
    if (mapped) {
        start = now(prep_clock);
        fit_coordinate_map(&map, work.data.nuclide_grid, work.data.length_nuclide_grid);
        map_setup = now(prep_clock) - start;
    }
    bool ok = measure(&work, mode, bins, mapped ? &map : NULL, lookups, warmup, offset,
                      prep_clock, dataset_setup, map_setup);
    free_workload(&work);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
