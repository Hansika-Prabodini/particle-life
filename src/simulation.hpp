#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace particle_life {

#pragma pack(push, 1)
struct Particle {
    double x;
    double y;
    double vx;
    double vy;
    std::uint8_t species;
};
#pragma pack(pop)

static_assert(sizeof(Particle) == 4 * sizeof(double) + sizeof(std::uint8_t),
              "Particle records must not contain padding");

class Simulation {
public:
    Simulation(std::size_t particle_count, std::uint32_t seed);

    void step();

    const std::vector<Particle>& particles() const { return particles_; }
    double checksum() const;

    static constexpr double width = 160.0;
    static constexpr double height = 90.0;
    static constexpr std::size_t species_count = 5;

private:
    static double wrapped_delta(double delta, double span);
    static double wrap(double value, double span);

    std::vector<Particle> particles_;
    std::vector<double> next_vx_;
    std::vector<double> next_vy_;
    double affinity_[species_count][species_count]{};

    // Uniform toroidal grid (cells are >= interaction radius on each axis).
    static constexpr std::size_t grid_cols = 13;
    static constexpr std::size_t grid_rows = 7;
    static constexpr std::size_t grid_cells = grid_cols * grid_rows;

    // Per-step scratch buffers, sized once in the constructor and reused.
    std::vector<std::uint32_t> particle_cell_;  // cell of each particle (original order)
    std::vector<std::uint32_t> cell_start_;     // grid_cells + 1 offsets
    std::vector<std::uint32_t> cell_fill_;      // fill cursor per cell
    std::vector<double> sx_;                    // cell-ordered SoA mirror
    std::vector<double> sy_;
    std::vector<std::uint8_t> sspecies_;
    std::vector<std::uint32_t> sidx_;
    std::vector<double> cand_x_;                // per-cell gathered candidates
    std::vector<double> cand_y_;
    std::vector<std::uint8_t> cand_species_;
    std::vector<std::uint32_t> cand_idx_;
};

}  // namespace particle_life
