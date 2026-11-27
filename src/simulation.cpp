#include "simulation.hpp"

#include <algorithm>
#include <cmath>
#include <random>

namespace particle_life {
namespace {

constexpr double interaction_radius = 12.0;
constexpr double interaction_radius_sq = interaction_radius * interaction_radius;
constexpr double repulsion_radius = 2.0;
constexpr double force_scale = 0.018;
constexpr double damping = 0.91;
constexpr double max_speed = 1.35;
constexpr double time_step = 0.42;
constexpr double width = Simulation::width;
constexpr double height = Simulation::height;

}  // namespace

Simulation::Simulation(std::size_t particle_count, std::uint32_t seed)
    : particles_(particle_count),
      next_vx_(particle_count),
      next_vy_(particle_count),
      particle_cell_(particle_count),
      cell_start_(grid_cells + 1),
      cell_fill_(grid_cells),
      sx_(particle_count),
      sy_(particle_count),
      sspecies_(particle_count),
      sidx_(particle_count),
      cand_x_(particle_count),
      cand_y_(particle_count),
      cand_species_(particle_count),
      cand_idx_(particle_count) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> x_dist(0.0, width);
    std::uniform_real_distribution<double> y_dist(0.0, height);
    std::uniform_real_distribution<double> velocity_dist(-0.08, 0.08);
    std::uniform_real_distribution<double> affinity_dist(-1.0, 1.0);

    for (std::size_t source = 0; source < species_count; ++source) {
        for (std::size_t target = 0; target < species_count; ++target) {
            affinity_[source][target] = affinity_dist(rng);
        }
        affinity_[source][source] = 0.45 + 0.08 * static_cast<double>(source);
    }

    for (std::size_t i = 0; i < particle_count; ++i) {
        particles_[i] = {
            x_dist(rng),
            y_dist(rng),
            velocity_dist(rng),
            velocity_dist(rng),
            static_cast<std::uint8_t>(i % species_count),
        };
    }
}

double Simulation::wrapped_delta(double delta, double span) {
    if (delta > span * 0.5) {
        return delta - span;
    }
    if (delta < -span * 0.5) {
        return delta + span;
    }
    return delta;
}

double Simulation::wrap(double value, double span) {
    if (value >= span) {
        value -= span;
    } else if (value < 0.0) {
        value += span;
    }
    return value;
}

void Simulation::step() {
    // Each cell is at least interaction_radius wide/tall, so every pair with
    // distance < interaction_radius lies within a cell's 3x3 toroidal
    // neighbourhood, and with 13x7 cells the 9 neighbour cells are distinct.
    static_assert(grid_cols >= 3 && grid_rows >= 3, "3x3 neighbourhood must be distinct");
    static_assert(width / static_cast<double>(grid_cols) >= interaction_radius,
                  "grid cell width must cover the interaction radius");
    static_assert(height / static_cast<double>(grid_rows) >= interaction_radius,
                  "grid cell height must cover the interaction radius");

    const std::size_t count = particles_.size();
    const double inv_cell_w = static_cast<double>(grid_cols) / width;
    const double inv_cell_h = static_cast<double>(grid_rows) / height;

    // (1) Counting sort of particle indices by cell (stable: ascending index
    //     within each cell), producing a cell-ordered SoA mirror.
    std::fill(cell_start_.begin(), cell_start_.end(), 0u);
    for (std::size_t i = 0; i < count; ++i) {
        const Particle& particle = particles_[i];
        long col = static_cast<long>(particle.x * inv_cell_w);
        long row = static_cast<long>(particle.y * inv_cell_h);
        col = std::min<long>(std::max<long>(col, 0), static_cast<long>(grid_cols) - 1);
        row = std::min<long>(std::max<long>(row, 0), static_cast<long>(grid_rows) - 1);
        const std::uint32_t cell = static_cast<std::uint32_t>(row) * grid_cols +
                                   static_cast<std::uint32_t>(col);
        particle_cell_[i] = cell;
        ++cell_start_[cell + 1];
    }
    for (std::size_t c = 0; c < grid_cells; ++c) {
        cell_start_[c + 1] += cell_start_[c];
        cell_fill_[c] = cell_start_[c];
    }
    for (std::size_t i = 0; i < count; ++i) {
        const Particle& particle = particles_[i];
        const std::uint32_t slot = cell_fill_[particle_cell_[i]]++;
        sx_[slot] = particle.x;
        sy_[slot] = particle.y;
        sspecies_[slot] = particle.species;
        sidx_[slot] = static_cast<std::uint32_t>(i);
    }

    for (std::size_t row = 0; row < grid_rows; ++row) {
        for (std::size_t col = 0; col < grid_cols; ++col) {
            const std::size_t cell = row * grid_cols + col;
            const std::uint32_t own_begin = cell_start_[cell];
            const std::uint32_t own_end = cell_start_[cell + 1];
            if (own_begin == own_end) {
                continue;
            }

            // (2) Merge the 9 neighbour cells' ascending index ranges once into a
            //     candidate list sorted by original index, gathered contiguously.
            std::uint32_t cursor[9];
            std::uint32_t end[9];
            int ranges = 0;
            for (int oy = -1; oy <= 1; ++oy) {
                const std::size_t nrow = (row + grid_rows + oy) % grid_rows;
                for (int ox = -1; ox <= 1; ++ox) {
                    const std::size_t ncol = (col + grid_cols + ox) % grid_cols;
                    const std::size_t ncell = nrow * grid_cols + ncol;
                    if (cell_start_[ncell] != cell_start_[ncell + 1]) {
                        cursor[ranges] = cell_start_[ncell];
                        end[ranges] = cell_start_[ncell + 1];
                        ++ranges;
                    }
                }
            }

            std::size_t cand_count = 0;
            while (ranges > 0) {
                int best = 0;
                std::uint32_t best_idx = sidx_[cursor[0]];
                for (int r = 1; r < ranges; ++r) {
                    const std::uint32_t idx = sidx_[cursor[r]];
                    if (idx < best_idx) {
                        best_idx = idx;
                        best = r;
                    }
                }
                const std::uint32_t slot = cursor[best];
                cand_x_[cand_count] = sx_[slot];
                cand_y_[cand_count] = sy_[slot];
                cand_species_[cand_count] = sspecies_[slot];
                cand_idx_[cand_count] = best_idx;
                ++cand_count;
                if (++cursor[best] == end[best]) {
                    --ranges;
                    cursor[best] = cursor[ranges];
                    end[best] = end[ranges];
                }
            }

            const double* __restrict const cx = cand_x_.data();
            const double* __restrict const cy = cand_y_.data();
            const std::uint8_t* __restrict const cs = cand_species_.data();
            const std::uint32_t* __restrict const ci = cand_idx_.data();

            // (3) Force accumulation for every particle in this cell, streaming
            //     the candidates in ascending original index (same order and
            //     expressions as the all-pairs loop). The self candidate is
            //     located once per particle and the scan is split around it.
            //     Own-cell particles appear in the merged list in ascending
            //     index order, so the self position only moves forward.
            std::size_t self = 0;
            for (std::uint32_t s = own_begin; s < own_end; ++s) {
                const std::uint32_t i = sidx_[s];
                while (ci[self] != i) {
                    ++self;
                }
                const double px = sx_[s];
                const double py = sy_[s];
                const double* const affinity_row = affinity_[sspecies_[s]];
                double force_x = 0.0;
                double force_y = 0.0;

                const auto scan = [&](std::size_t k_begin, std::size_t k_end) {
                    for (std::size_t k = k_begin; k < k_end; ++k) {
                        const double dx = wrapped_delta(cx[k] - px, width);
                        // fl(dx*dx + dy*dy) >= dx*dx under round-to-nearest, so
                        // this early reject matches the full test bit-for-bit.
                        if (dx * dx >= interaction_radius_sq) {
                            continue;
                        }
                        const double dy = wrapped_delta(cy[k] - py, height);
                        const double distance_sq = dx * dx + dy * dy;

                        if (distance_sq <= 1.0e-12 || distance_sq >= interaction_radius_sq) {
                            continue;
                        }

                        const double distance = std::sqrt(distance_sq);
                        double strength;
                        if (distance < repulsion_radius) {
                            strength = distance / repulsion_radius - 1.0;
                        } else {
                            const double envelope =
                                1.0 - std::abs(2.0 * distance / interaction_radius - 1.0);
                            strength = affinity_row[cs[k]] * envelope;
                        }

                        const double scaled = force_scale * strength / distance;
                        force_x += dx * scaled;
                        force_y += dy * scaled;
                    }
                };
                scan(0, self);
                scan(self + 1, cand_count);

                const Particle& particle = particles_[i];
                double vx = (particle.vx + force_x) * damping;
                double vy = (particle.vy + force_y) * damping;
                const double speed_sq = vx * vx + vy * vy;
                if (speed_sq > max_speed * max_speed) {
                    const double scale = max_speed / std::sqrt(speed_sq);
                    vx *= scale;
                    vy *= scale;
                }

                next_vx_[i] = vx;
                next_vy_[i] = vy;
            }
        }
    }

    for (std::size_t i = 0; i < particles_.size(); ++i) {
        Particle& particle = particles_[i];
        particle.vx = next_vx_[i];
        particle.vy = next_vy_[i];
        particle.x = wrap(particle.x + particle.vx * time_step, width);
        particle.y = wrap(particle.y + particle.vy * time_step, height);
    }
}

double Simulation::checksum() const {
    long double result = 0.0;
    for (std::size_t i = 0; i < particles_.size(); ++i) {
        const Particle& particle = particles_[i];
        const long double weight = static_cast<long double>((i % 97) + 1);
        result += weight * (particle.x * 0.7 + particle.y * 1.3 + particle.vx * 2.1 +
                            particle.vy * 2.9 + static_cast<double>(particle.species) * 0.17);
    }
    return static_cast<double>(result);
}

}  // namespace particle_life
