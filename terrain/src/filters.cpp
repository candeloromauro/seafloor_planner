#include "filters.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace offline::terrain {

Grid::Grid(int row_count, int col_count, float initial) : rows(row_count), cols(col_count) {
    if (rows < 1 || cols < 1)
        throw std::invalid_argument("Raster dimensions must be positive");
    const auto count = static_cast<std::size_t>(rows) * static_cast<std::size_t>(cols);
    if (count / static_cast<std::size_t>(cols) != static_cast<std::size_t>(rows))
        throw std::invalid_argument("Raster size overflow");
    values.assign(count, initial);
}

std::size_t Grid::index(int row, int col) const {
    return static_cast<std::size_t>(row) * static_cast<std::size_t>(cols) + col;
}

void validate(const Grid& grid) {
    if (grid.rows < 2 || grid.cols < 2 ||
        grid.values.size() != static_cast<std::size_t>(grid.rows) * grid.cols)
        throw std::invalid_argument("Analysis needs a consistent raster of at least 2 by 2 cells");
}

namespace detail {
namespace {

int boundary_index(int index, int size, Boundary boundary) {
    if (index >= 0 && index < size) return index;
    if (boundary == Boundary::nearest) return std::clamp(index, 0, size - 1);
    // Half-sample reflection: ... b a | a b c d | d c ... . This is SciPy's
    // 'reflect', not the similarly named whole-sample 'mirror' boundary.
    const auto period = 2LL * size;
    auto wrapped = (static_cast<long long>(index) % period + period) % period;
    if (wrapped >= size) wrapped = period - 1 - wrapped;
    return static_cast<int>(wrapped);
}

template<class Number>
std::vector<Number> filter_axis(const std::vector<Number>& values, int rows, int cols,
                                const std::vector<double>& kernel, int axis,
                                Boundary boundary) {
    std::vector<Number> result(values.size());
    const int radius = static_cast<int>(kernel.size() / 2);
    for (int row = 0; row < rows; ++row) {
        for (int col = 0; col < cols; ++col) {
            const auto sample = [&](int offset) -> double {
                const int r = boundary_index(row + (axis == 0 ? offset : 0), rows, boundary);
                const int c = boundary_index(col + (axis == 1 ? offset : 0), cols, boundary);
                return values[static_cast<std::size_t>(r) * cols + c];
            };
            double sum;
            if (kernel.size() == 3 && kernel[0] == -1 && kernel[1] == 0 && kernel[2] == 1) {
                // SciPy uses the antisymmetric difference. Retain its negative
                // zero on a flat surface, because atan2 distinguishes +/-0.
                sum = -1.0 * (sample(-1) - sample(1));
            } else {
                // All other kernels here are symmetric. Pair opposite samples
                // in the same order as the reference correlation operation.
                sum = sample(0) * kernel[radius];
                for (int offset = -radius; offset < 0; ++offset)
                    sum += (sample(offset) + sample(-offset)) * kernel[offset + radius];
            }
            result[static_cast<std::size_t>(row) * cols + col] = static_cast<Number>(sum);
        }
    }
    return result;
}

} // namespace

Grid fill_nearest(const Grid& input) {
    validate(input);
    if (std::none_of(input.values.begin(), input.values.end(), [](float x) { return std::isfinite(x); }))
        throw std::invalid_argument("DEM contains no finite elevations");
    Grid filled = input;
    const double infinity = std::numeric_limits<double>::infinity();
    std::vector<double> vertical_distance(input.values.size(), infinity);
    std::vector<int> source_row(input.values.size(), -1);

    // First find the nearest supported row in each column. The second pass
    // compares squared-distance parabolas across columns, giving an exact
    // Euclidean nearest neighbour in linear time, rather than a flood fill.
    for (int col = 0; col < input.cols; ++col) {
        int nearest = -1;
        for (int row = 0; row < input.rows; ++row) {
            if (std::isfinite(input(row, col))) nearest = row;
            if (nearest >= 0) {
                const auto i = input.index(row, col);
                const double delta = row - nearest;
                vertical_distance[i] = delta * delta;
                source_row[i] = nearest;
            }
        }
        nearest = -1;
        for (int row = input.rows - 1; row >= 0; --row) {
            if (std::isfinite(input(row, col))) nearest = row;
            if (nearest < 0) continue;
            const auto i = input.index(row, col);
            const double delta = nearest - row;
            if (delta * delta < vertical_distance[i]) {
                vertical_distance[i] = delta * delta;
                source_row[i] = nearest;
            }
        }
    }

    std::vector<int> sites(input.cols);
    std::vector<double> starts(static_cast<std::size_t>(input.cols) + 1);
    for (int row = 0; row < input.rows; ++row) {
        int last = -1;
        for (int col = 0; col < input.cols; ++col) {
            const double distance = vertical_distance[input.index(row, col)];
            if (!std::isfinite(distance)) continue;
            double intersection = -infinity;
            while (last >= 0) {
                const int previous = sites[last];
                const double previous_distance = vertical_distance[input.index(row, previous)];
                intersection = ((distance + static_cast<double>(col) * col) -
                                (previous_distance + static_cast<double>(previous) * previous)) /
                               (2.0 * (col - previous));
                if (intersection > starts[last]) break;
                --last;
            }
            ++last;
            sites[last] = col;
            starts[last] = last == 0 ? -infinity : intersection;
            starts[last + 1] = infinity;
        }
        int site = 0;
        for (int col = 0; col < input.cols; ++col) {
            // Equal distances choose the lower column, then the lower row,
            // matching the current SciPy distance-transform reference.
            while (site < last && starts[site + 1] < col) ++site;
            const int source_col = sites[site];
            filled(row, col) = input(source_row[input.index(row, source_col)], source_col);
        }
    }
    return filled;
}

Grid correlate_axis(const Grid& input, const std::vector<double>& kernel, int axis,
                    Boundary boundary) {
    Grid result(input.rows, input.cols);
    result.values = filter_axis(input.values, input.rows, input.cols, kernel, axis, boundary);
    return result;
}

Grid gaussian(const Grid& input, double sigma, Boundary boundary, bool double_passes) {
    if (sigma <= 1e-15) return input;
    const int radius = static_cast<int>(4.0 * sigma + 0.5);
    std::vector<double> weights(2 * radius + 1);
    double total = 0.0;
    for (int offset = -radius; offset <= radius; ++offset) {
        const double x = offset;
        weights[offset + radius] = std::exp(-0.5 * x * x / (sigma * sigma));
        total += weights[offset + radius];
    }
    for (auto& weight : weights) weight /= total;
    if (!double_passes)
        return correlate_axis(correlate_axis(input, weights, 0, boundary), weights, 1, boundary);

    // The initial Python smoothing converts the DEM to double first. Later
    // Gaussian filters operate on float32, so they must not use this branch.
    std::vector<double> values(input.values.begin(), input.values.end());
    values = filter_axis(values, input.rows, input.cols, weights, 0, boundary);
    values = filter_axis(values, input.rows, input.cols, weights, 1, boundary);
    Grid result(input.rows, input.cols);
    std::transform(values.begin(), values.end(), result.values.begin(),
                   [](double value) { return static_cast<float>(value); });
    return result;
}

Grid gradient(const Grid& input, int axis) {
    Grid result(input.rows, input.cols);
    for (int row = 0; row < input.rows; ++row) {
        for (int col = 0; col < input.cols; ++col) {
            const int coordinate = axis == 0 ? row : col;
            const int size = axis == 0 ? input.rows : input.cols;
            const int left = std::max(coordinate - 1, 0);
            const int right = std::min(coordinate + 1, size - 1);
            const float a = axis == 0 ? input(left, col) : input(row, left);
            const float b = axis == 0 ? input(right, col) : input(row, right);
            result(row, col) = (b - a) / static_cast<float>(right - left);
        }
    }
    return result;
}

Grid box_mean(const Grid& input, int window) {
    Grid result(input.rows, input.cols);
    const int radius = window / 2;
    const float count = static_cast<float>(window * window);
    for (int row = 0; row < input.rows; ++row) {
        for (int col = 0; col < input.cols; ++col) {
            double sum = 0.0;
            for (int dr = -radius; dr <= radius; ++dr)
                for (int dc = -radius; dc <= radius; ++dc)
                    sum += input(std::clamp(row + dr, 0, input.rows - 1),
                                 std::clamp(col + dc, 0, input.cols - 1));
            result(row, col) = static_cast<float>(sum) / count;
        }
    }
    return result;
}

} // namespace detail
} // namespace offline::terrain
