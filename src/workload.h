#ifndef WORKLOAD_H
#define WORKLOAD_H

#include "energy_index.h"

typedef struct {
    EnergyIndex index;
    SimulationData data;
    Inputs input;
    enum { QUERY_UNIFORM, QUERY_SKEW, QUERY_HOTSPOT, QUERY_TWO_HOTSPOTS } queries;
} Workload;

static inline void accumulate(const NuclideGridPoint *low, double energy,
                              double concentration, double output[5])
{
    const NuclideGridPoint *high = low + 1;
    const double f = (high->energy - energy) / (high->energy - low->energy);
    const double xs[5] = {
        high->total_xs - f * (high->total_xs - low->total_xs),
        high->elastic_xs - f * (high->elastic_xs - low->elastic_xs),
        high->absorbtion_xs - f * (high->absorbtion_xs - low->absorbtion_xs),
        high->fission_xs - f * (high->fission_xs - low->fission_xs),
        high->nu_fission_xs - f * (high->nu_fission_xs - low->nu_fission_xs)
    };
    for (int channel = 0; channel < 5; ++channel)
        output[channel] += xs[channel] * concentration;
}

static inline __attribute__((always_inline)) void
calculate(const Workload *work, double energy, int mat, double output[5], Mode mode)
{
    const SimulationData *data = &work->data;
    const Inputs *input = &work->input;
    if (mode == OFFICIAL_HASH || mode == UNIONIZED_SEARCH || mode == NUCLIDE_SEARCH) {
        int grid_type = mode == OFFICIAL_HASH ? HASH
                        : mode == UNIONIZED_SEARCH ? UNIONIZED : NUCLIDE;
        calculate_macro_xs(energy, mat, input->n_isotopes, input->n_gridpoints,
                           data->num_nucs, data->concs, data->unionized_energy_array,
                           data->index_grid, data->nuclide_grid, data->mats,
                           output, grid_type, input->hash_bins, data->max_num_nucs);
        return;
    }

    const EnergyIndex *index = &work->index;
    Query query = make_query(map_coordinate(index->map, energy), index->bins, mode);
    size_t row = (size_t)mat * data->max_num_nucs;
    for (int channel = 0; channel < 5; ++channel)
        output[channel] = 0.0;

    for (int j = 0; j < data->num_nucs[mat]; ++j) {
        uint32_t nuc = (uint32_t)data->mats[row + j];
        const NuclideGridPoint *grid = data->nuclide_grid + (size_t)nuc * index->points;
        uint32_t lo = indexed_bracket(index, grid, energy, query, nuc, mode);
        accumulate(grid + lo, energy, data->concs[row + j], output);
    }
}

static inline double skew_energy(double energy)
{
    double square = energy * energy;
    return square * square;
}

static inline double hotspot_energy(double energy)
{
    if (energy < 0.125)
        return 3.5 * energy;
    if (energy <= 0.875)
        return 0.4375 + (energy - 0.125) / 24.0;
    return 0.46875 + (energy - 0.875) * 4.25;
}

static inline double two_hotspot_energy(double energy)
{
    if (energy < 0.25)
        return 1.75 * energy;
    if (energy < 0.5)
        return 0.4375 + (energy - 0.25) / 16.0;
    if (energy < 0.75)
        return 0.453125 + (energy - 0.5) * 1.125;
    if (energy < 0.875)
        return 0.734375 + (energy - 0.75) / 8.0;
    return 0.75 + (energy - 0.875) * 2.0;
}

static inline double query_energy(const Workload *work, double energy)
{
    if (work->queries == QUERY_SKEW)
        return skew_energy(energy);
    if (work->queries == QUERY_HOTSPOT)
        return hotspot_energy(energy);
    if (work->queries == QUERY_TWO_HOTSPOTS)
        return two_hotspot_energy(energy);
    return energy;
}

static inline bool configure_profile(Workload *work, const char *profile)
{
    bool joint_skew = !strcmp(profile, "joint-skew");
    bool grid_skew = !strcmp(profile, "grid-skew") || joint_skew;
    bool mixed = !strcmp(profile, "mixed-hotspot");
    bool hotspot = !strcmp(profile, "joint-hotspot") || mixed;
    bool two_hotspots = !strcmp(profile, "two-hotspots");
    if (!grid_skew && !hotspot && !two_hotspots && strcmp(profile, "uniform"))
        return false;

    // Passing NULL data lets the caller validate the profile before allocation.
    if (work->data.nuclide_grid && (grid_skew || hotspot || two_hotspots)) {
        size_t points = (size_t)work->input.n_gridpoints;
        for (size_t nuc = 0; nuc < (size_t)work->input.n_isotopes; ++nuc) {
            NuclideGridPoint *grid = work->data.nuclide_grid + nuc * points;
            if ((mixed && nuc % 3 == 0) || (two_hotspots && nuc % 4 == 0))
                continue;
            for (size_t i = 0; i < points; ++i) {
                double energy = grid[i].energy;
                if (grid_skew || (mixed && nuc % 3 == 1))
                    grid[i].energy = skew_energy(energy);
                else if (two_hotspots && nuc % 4 != 1)
                    grid[i].energy = two_hotspot_energy(energy);
                else
                    grid[i].energy = hotspot_energy(energy);
            }
        }
    }
    work->queries = joint_skew ? QUERY_SKEW : hotspot ? QUERY_HOTSPOT
                 : two_hotspots ? QUERY_TWO_HOTSPOTS : QUERY_UNIFORM;
    return true;
}

#endif
