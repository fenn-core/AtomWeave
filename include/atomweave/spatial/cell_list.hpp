#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>
#include "state/particle_state.hpp"


namespace atomweave::spatial
{

template <typename TReal> class CellList
{
    std::size_t cells_per_axis_;
    TReal cell_width_;
    std::vector<std::size_t> cell_offsets_;
    std::vector<std::size_t> particle_indices_;
    std::vector<std::size_t> cell_counts_;

    [[nodiscard]] std::size_t axis_index(TReal particle_coord) const
    {
        return std::min(std::floor(particle_coord / cell_width_),
                        (cells_per_axis_ - 1.0));
    }

    [[nodiscard]] std::size_t wrap_cell_coordinate(std::int64_t coord) const
    {
        if (coord == -1)
        {
            return cells_per_axis_ - 1;
        }
        if (static_cast<std::size_t>(coord) == cells_per_axis_)
        {
            return 0;
        }
        return coord;
    }

  public:
    explicit CellList(TReal box_length, TReal search_radius)
    {
        constexpr auto size_max = std::numeric_limits<std::size_t>::max();
        constexpr auto digits_max = std::numeric_limits<std::size_t>::digits;

        if (box_length <= 0 || !std::isfinite(box_length) || search_radius <= 0 ||
            !std::isfinite(search_radius) ||
            box_length / search_radius >= std::ldexp(1.0, digits_max))
        {
            throw std::invalid_argument("Invalid box length and/or search radius");
        }

        cells_per_axis_ = std::max(1.0, std::floor(box_length / search_radius));

        if (cells_per_axis_ < 3)
        {
            throw std::invalid_argument("Invalid cells per axis value");
        }

        cell_width_ = box_length / cells_per_axis_;

        if (cells_per_axis_ > (size_max - 1) / cells_per_axis_ / cells_per_axis_)
        {
            throw std::overflow_error("Cell count overflow");
        }

        std::size_t cell_count = cells_per_axis_ * cells_per_axis_ * cells_per_axis_;

        cell_offsets_.resize(cell_count + 1);
        cell_counts_.resize(cell_count);
    }

    [[nodiscard]] std::size_t cell_count() const
    {
        return cell_counts_.size();
    }

    [[nodiscard]] std::size_t cells_per_axis() const
    {
        return cells_per_axis_;
    }

    [[nodiscard]] TReal cell_width() const
    {
        return cell_width_;
    }

    [[nodiscard]] std::size_t cell_index(TReal x, TReal y, TReal z) const
    {
        const auto c_x = axis_index(x);
        const auto c_y = axis_index(y);
        const auto c_z = axis_index(z);
        return c_x + cells_per_axis_ * c_y + cells_per_axis_ * cells_per_axis_ * c_z;
    }

    [[nodiscard]] std::array<std::size_t, 27> neighboring_cells(std::size_t cell) const
    {
        assert(cells_per_axis_ >= 3);
        assert(cell < cell_count());

        std::array<std::size_t, 27> neighbors{};
        std::size_t neighbor_count = 0;

        const std::size_t i = cell % cells_per_axis_;
        const std::size_t j =
            static_cast<std::size_t>(std::floor(cell / cells_per_axis_)) %
            cells_per_axis_;
        const auto k = static_cast<std::size_t>(
            std::floor(cell / (cells_per_axis_ * cells_per_axis_)));

        for (int u = -1; u <= 1; ++u)
        {
            for (int v = -1; v <= 1; ++v)
            {
                for (int s = -1; s <= 1; ++s)
                {
                    neighbors[neighbor_count] =
                        wrap_cell_coordinate(static_cast<std::int64_t>(i) + u) +
                        cells_per_axis_ *
                            wrap_cell_coordinate(static_cast<std::int64_t>(j) + v) +
                        cells_per_axis_ * cells_per_axis_ *
                            wrap_cell_coordinate(static_cast<std::int64_t>(k) + s);

                    ++neighbor_count;
                }
            }
        }

        return neighbors;
    }

    [[nodiscard]] std::span<const std::size_t> particles(std::size_t cell) const
    {
        assert(cell + 1 < cell_offsets_.size());

        const auto offset = cell_offsets_[cell];
        const auto length = cell_offsets_[cell + 1] - offset;

        return std::span{particle_indices_}.subspan(offset, length);
    }

    void build(const state::ParticleState<TReal> &state)
    {
        const auto particle_count = state.size();
        particle_indices_.resize(particle_count);
        std::ranges::fill(cell_counts_, 0);

        for (std::size_t i = 0; i < particle_count; ++i)
        {
            const auto idx =
                cell_index(state.position.x[i], state.position.y[i], state.position.z[i]);
            ++cell_counts_[idx];
        }

        std::exclusive_scan(cell_counts_.begin(), cell_counts_.end(),
                            cell_offsets_.begin(), std::size_t{0});

        const auto cell_count = cells_per_axis_ * cells_per_axis_ * cells_per_axis_;
        cell_offsets_[cell_count] = particle_count;

        for (std::size_t i = 0; i < particle_count; ++i)
        {
            const auto idx =
                cell_index(state.position.x[i], state.position.y[i], state.position.z[i]);

            particle_indices_[cell_offsets_[idx + 1] - cell_counts_[idx]] = i;
            --cell_counts_[idx];
        }
    }
};

} // namespace atomweave::spatial