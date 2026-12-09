// Voxel stepping and echo classification follow OccPy 0.3.0 (MIT), Raytracer.cpp.
// OccPy Raytracer.cpp copyright 2023 Daniel Kükenbrink.
// See https://github.com/dkueken/OccPy. Count storage is limited to relevant
// columns, but entry, voxel faces and step ties use the whole acquisition grid.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace {
using XYZ = std::array<double, 3>;
using Cell = std::array<int32_t, 3>;

struct Grid {
    const double* lower;
    const double* upper;
    const int32_t* shape;

    Cell cell(const XYZ& point) const {
        Cell result;
        for (int axis = 0; axis < 3; ++axis) {
            const auto size = upper[axis] - lower[axis];
            result[axis] = static_cast<int32_t>(std::floor((point[axis] - lower[axis]) / size * shape[axis]));
        }
        return result;
    }

    bool contains(const Cell& point) const {
        for (int axis = 0; axis < 3; ++axis) {
            if (point[axis] < 0 || point[axis] >= shape[axis]) {
                return false;
            }
        }
        return true;
    }

    bool entry(const double* sensor, const XYZ& direction, double& enter) const {
        double leave = std::numeric_limits<double>::infinity();
        enter = -leave;
        for (int axis = 0; axis < 3; ++axis) {
            const auto a = (lower[axis] - sensor[axis]) / direction[axis];
            const auto b = (upper[axis] - sensor[axis]) / direction[axis];
            const auto near = std::min(a, b);
            const auto far = std::max(a, b);
            if (enter > far || near > leave) {
                return false;
            }
            enter = std::max(enter, near);
            leave = std::min(leave, far);
        }
        enter = std::max(0.0, enter);
        return true;
    }
};

struct Counts {
    const int32_t* rectangle;  // x start, y start, x stop, y stop
    const int32_t* first_layer;
    const int64_t* offsets;
    uint32_t* values;

    struct Column {
        uint32_t* base;
        int32_t first;
        int32_t stop;

        uint32_t* at(int32_t z) const {
            return z >= first && z < stop ? base + 3LL * (z - first) : nullptr;
        }
    };

    // Does the ray, from its grid entry to its grid exit, pass over this rectangle (with one voxel of margin)?
    bool reaches(const Grid& grid, const double* sensor, const XYZ& direction, double enter) const {
        double low = enter, high = std::numeric_limits<double>::infinity();
        for (int axis = 0; axis < 3; ++axis) {  // grid exit
            const auto bound = direction[axis] > 0.0 ? grid.upper[axis] : grid.lower[axis];
            high = std::min(high, (bound - sensor[axis]) / direction[axis]);
        }
        for (int axis = 0; axis < 2; ++axis) {
            const auto size = (grid.upper[axis] - grid.lower[axis]) / grid.shape[axis];
            const auto a = (grid.lower[axis] + (rectangle[axis] - 1) * size - sensor[axis]) / direction[axis];
            const auto b = (grid.lower[axis] + (rectangle[axis + 2] + 1) * size - sensor[axis]) / direction[axis];
            low = std::max(low, std::min(a, b));
            high = std::min(high, std::max(a, b));
        }
        return low <= high;
    }

    bool owns(const Grid& grid, const XYZ& point) const {
        auto cell = grid.cell(point);
        for (int axis = 0; axis < 2; ++axis) {
            cell[axis] = std::clamp(cell[axis], 0, grid.shape[axis] - 1);
        }
        return cell[0] >= rectangle[0] && cell[0] < rectangle[2] && cell[1] >= rectangle[1] && cell[1] < rectangle[3];
    }

    Column column_at(int32_t x, int32_t y) const {
        if (x < rectangle[0] || y < rectangle[1] || x >= rectangle[2] || y >= rectangle[3]) {
            return {nullptr, 0, 0};
        }
        const int64_t column = int64_t(x - rectangle[0]) * (rectangle[3] - rectangle[1]) + y - rectangle[1];
        const int32_t first = first_layer[column];
        const int64_t start = offsets[column];
        const auto stop = static_cast<int32_t>(first + offsets[column + 1] - start);
        return {values + 3 * start, first, stop};
    }
};

double distance_squared(const XYZ& point, const double* origin) {
    double result = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        const auto delta = point[axis] - origin[axis];
        result += delta * delta;
    }
    return result;
}

template<bool Multi>
void trace_pulse(const Grid& grid, const Counts& counts, const double* coords, const double* sensor,
                 const uint8_t* returns, int n, int64_t* stats, bool owned) {
    std::array<XYZ, 15> echoes;
    for (int i = 0; i < n; ++i) {
        auto& echo = echoes[Multi ? returns[i] - 1 : 0];
        std::copy_n(coords + 3 * i, 3, echo.begin());
    }
    XYZ direction;
    for (int axis = 0; axis < 3; ++axis) {
        direction[axis] = echoes[n - 1][axis] - sensor[axis];
        if (!std::isfinite(direction[axis])) {
            return;
        }
        if (direction[axis] == 0.0) {
            direction[axis] = std::numeric_limits<double>::min();
        }
    }
    double enter;
    if (!grid.entry(sensor, direction, enter) || !std::isfinite(enter)) {
        return;
    }
    if (owned && !counts.reaches(grid, sensor, direction, enter)) {
        return;  // the ray never crosses this tile's columns
    }
    // A tile counts the pulse statistics for pulses whose last echo lies in its columns.
    const bool count_stats = !owned || counts.owns(grid, echoes[n - 1]);
    if (count_stats) {
        ++stats[0];
    }
    XYZ start;
    for (int axis = 0; axis < 3; ++axis) {
        start[axis] = sensor[axis] + enter * direction[axis];
    }

    std::array<Cell, 15> targets;
    int outside = 0;
    int hit = 0;
    const auto entry_distance = enter > 0.0 ? std::sqrt(distance_squared(start, sensor)) : 0.0;
    for (int i = 0; i < n; ++i) {
        targets[i] = grid.cell(echoes[i]);
        if constexpr (Multi) {
            outside += !grid.contains(targets[i]);
        }
        if (entry_distance > 0.0) {
            hit += std::sqrt(distance_squared(echoes[i], sensor)) < entry_distance;
        }
    }
    Cell position = grid.cell(start);
    Cell step;
    XYZ face, delta;
    for (int axis = 0; axis < 3; ++axis) {
        if (position[axis] == grid.shape[axis]) {
            --position[axis];
        }
        const bool forward = direction[axis] >= 0.0;
        step[axis] = forward ? 1 : -1;
        const auto size = grid.upper[axis] - grid.lower[axis];
        const auto fraction = double(position[axis] + int(forward)) / grid.shape[axis];
        const auto boundary = grid.lower[axis] + fraction * size;
        face[axis] = enter + (boundary - start[axis]) / direction[axis];
        delta[axis] = (size / grid.shape[axis]) / std::abs(direction[axis]);
    }

    auto column = counts.column_at(position[0], position[1]);
    while (grid.contains(position)) {
        auto* cell = column.at(position[2]);
        if (hit < n && targets[hit] == position) {
            do {
                if (cell) {
                    ++cell[0];
                }
                ++hit;
            } while (hit < n && targets[hit] == position);
        } else if (cell) {
            ++cell[hit < n ? 1 : 2];
        }
        const auto next = std::min({face[0], face[1], face[2]});
        const bool x = face[0] == next;
        const bool y = face[1] == next;
        if (x) {
            position[0] += step[0];
            face[0] += delta[0];
        }
        if (y) {
            position[1] += step[1];
            face[1] += delta[1];
        }
        if (face[2] == next) {
            position[2] += step[2];
            face[2] += delta[2];
        }
        if (x || y) {
            column = counts.column_at(position[0], position[1]);
        }
    }
    if constexpr (Multi) {
        if (count_stats && hit < n - outside) {
            stats[1] += n - hit;
        }
    }
}
}  // namespace

extern "C" void trace_rays(const double* lower, const double* upper, const int32_t* shape,
                           const int32_t* rectangle, const int32_t* first_layer, const int64_t* offsets,
                           uint32_t* values, const double* coords, const double* sensors,
                           const uint8_t* returns, const int32_t* pulses, int32_t n, int64_t* stats,
                           int32_t owned) {
    const Grid grid{lower, upper, shape};
    const Counts counts{rectangle, first_layer, offsets, values};
    if (pulses) {
        for (int32_t i = 0; i < n; ++i) {
            const int32_t first = pulses[i];
            trace_pulse<true>(grid, counts, coords + 3LL * first, sensors + 3LL * i,
                              returns + first, pulses[i + 1] - first, stats, owned != 0);
        }
    } else {
        for (int32_t i = 0; i < n; ++i) {
            trace_pulse<false>(grid, counts, coords + 3LL * i, sensors + 3LL * i, nullptr, 1, stats, owned != 0);
        }
    }
}

extern "C" void sum_counts(const int32_t* rectangle, const int32_t* first_layer, const int64_t* offsets,
                            uint32_t* source, const int32_t* start, const int32_t* stop, uint64_t* dest) {
    const int64_t ny = stop[1] - start[1], nz = stop[2] - start[2];
    for (int32_t x = std::max(start[0], rectangle[0]); x < std::min(stop[0], rectangle[2]); ++x) {
        for (int32_t y = std::max(start[1], rectangle[1]); y < std::min(stop[1], rectangle[3]); ++y) {
            const int64_t col = int64_t(x - rectangle[0]) * (rectangle[3] - rectangle[1]) + y - rectangle[1];
            const int64_t base = offsets[col];
            const auto first = first_layer[col];
            const int64_t lower = std::max(start[2], first);
            const int64_t upper = std::min(int64_t(stop[2]), first + offsets[col + 1] - base);
            if (lower >= upper) {
                continue;
            }
            auto* to = dest + 3 * (((x - start[0]) * ny + (y - start[1])) * nz + lower - start[2]);
            const auto* from = source + 3 * (base + lower - first);
            for (int64_t i = 0; i < 3 * (upper - lower); ++i) {
                to[i] += from[i];
            }
        }
    }
}
