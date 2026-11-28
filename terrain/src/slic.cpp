// Masked 2-D SLIC adapted from scikit-image 0.25.2. See THIRD_PARTY_NOTICES.md.
#include "offline/segmentation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>

namespace offline::terrain {
namespace {

// The reference initialization is O(valid cells * centroids). Refuse oversized
// problems explicitly instead of quietly coarsening the user's requested scale.
constexpr int maximum_centroids = 10000;

struct Point { double row = 0, col = 0; };
struct Samples {
    int rows, cols;
    std::size_t channels;
    std::vector<std::uint8_t> valid;
    std::vector<Point> coordinates;
    std::vector<float> values;  // Pixel-major, contiguous channels.
};

const Grid& channel(const Features& f, const std::string& name) {
    if (name == "slope") return f.slope;
    if (name == "k1") return f.k1;
    if (name == "k2") return f.k2;
    if (name == "vrm") return f.vrm;
    if (name == "bpi") return f.bpi;
    if (name == "aspect") return f.aspect;
    throw std::invalid_argument("Unknown SLIC feature: " + name);
}

Samples normalize_features(const Features& features, const SegmentationSettings& settings) {
    const auto& first = channel(features, settings.channels.front());
    validate(first);
    const std::size_t pixels = first.values.size(), count = settings.channels.size();
    Samples out{first.rows, first.cols, count, std::vector<std::uint8_t>(pixels, 1), {},
                std::vector<float>(pixels * count)};
    // Preserve the Python float32 reduction order for the stacked feature array.
    // Each channel is standardized independently before SLIC's global [0,1]
    // scaling. These channels are terrain measurements, never RGB colours.
    for (std::size_t c = 0; c < count; ++c) {
        const auto& grid = channel(features, settings.channels[c]);
        validate(grid);
        if (grid.rows != first.rows || grid.cols != first.cols)
            throw std::invalid_argument("SLIC feature shapes differ");
        float sum = 0;
        std::size_t finite_count = 0;
        for (float v : grid.values) if (std::isfinite(v)) { sum += v; ++finite_count; }
        if (!finite_count) throw std::invalid_argument("SLIC channel has no finite samples");
        const float mean = static_cast<float>(static_cast<double>(sum) / finite_count);
        float variance = 0;
        for (float v : grid.values) if (std::isfinite(v)) {
            const float difference = v - mean;
            variance += difference * difference;
        }
        const float scale = std::sqrt(static_cast<float>(static_cast<double>(variance) / finite_count)) + 1e-9f;
        for (std::size_t i = 0; i < pixels; ++i) {
            const float value = (grid.values[i] - mean) / scale;
            out.values[i * count + c] = value;
            out.valid[i] = out.valid[i] && std::isfinite(value);
        }
    }
    float minimum = std::numeric_limits<float>::infinity(), maximum = -minimum;
    for (std::size_t i = 0; i < pixels; ++i) if (out.valid[i]) {
        out.coordinates.push_back({static_cast<double>(i / out.cols), static_cast<double>(i % out.cols)});
        for (std::size_t c = 0; c < count; ++c) {
            minimum = std::min(minimum, out.values[i * count + c]);
            maximum = std::max(maximum, out.values[i * count + c]);
        }
    }
    if (out.coordinates.empty()) throw std::invalid_argument("SLIC has no common finite support");
    const float range = maximum == minimum ? 1.0f : maximum - minimum;
    const float ratio = static_cast<float>(1.0 / settings.compactness);
    for (std::size_t i = 0; i < pixels; ++i)
        for (std::size_t c = 0; c < count; ++c)
            out.values[i * count + c] = out.valid[i] ? ((out.values[i * count + c] - minimum) / range) * ratio : 0;
    return out;
}

std::vector<std::size_t> sample_indices(std::size_t size, std::size_t count, std::mt19937& rng) {
    std::vector<std::size_t> indices(size);
    std::iota(indices.begin(), indices.end(), 0);
    // NumPy RandomState's shuffle uses masked rejection, not a standard-library
    // distribution (whose implementation varies). This preserves seed identity.
    for (std::size_t i = size - 1; i > 0; --i) {
        std::uint32_t mask = static_cast<std::uint32_t>(i);
        mask |= mask >> 1; mask |= mask >> 2; mask |= mask >> 4;
        mask |= mask >> 8; mask |= mask >> 16;
        std::uint32_t chosen;
        do { chosen = rng() & mask; } while (chosen > i);
        std::swap(indices[i], indices[chosen]);
    }
    indices.resize(count);
    std::sort(indices.begin(), indices.end());
    return indices;
}

double squared_distance(const Point& a, const Point& b) {
    const double dr = a.row - b.row, dc = a.col - b.col;
    return dr * dr + dc * dc;
}

std::vector<Point> initial_centroids(const Samples& data, std::size_t count, const SlicTuning& tuning) {
    std::mt19937 rng(tuning.seed);
    const auto chosen = sample_indices(data.coordinates.size(), count, rng);
    std::vector<Point> centers;
    for (auto i : chosen) centers.push_back(data.coordinates[i]);
    const auto dense_count = std::min(data.coordinates.size(), tuning.samples_per_centroid * count);
    std::vector<std::size_t> dense;
    if (dense_count < data.coordinates.size()) dense = sample_indices(data.coordinates.size(), dense_count, rng);
    else { dense.resize(dense_count); std::iota(dense.begin(), dense.end(), 0); }
    // Lloyd iterations distribute the initial centers over the supported cells.
    // Empty clusters keep their old position, as in scipy.cluster.vq.kmeans2.
    for (int iteration = 0; iteration < tuning.initial_iterations; ++iteration) {
        std::vector<Point> sums(count);
        std::vector<std::size_t> sizes(count, 0);
        for (auto i : dense) {
            std::size_t best = 0;
            double distance = std::numeric_limits<double>::infinity();
            for (std::size_t k = 0; k < count; ++k) {
                const double candidate = squared_distance(data.coordinates[i], centers[k]);
                if (candidate < distance) { best = k; distance = candidate; }
            }
            sums[best].row += data.coordinates[i].row;
            sums[best].col += data.coordinates[i].col;
            ++sizes[best];
        }
        for (std::size_t k = 0; k < count; ++k) if (sizes[k])
            centers[k] = {sums[k].row / sizes[k], sums[k].col / sizes[k]};
    }
    return centers;
}

float centroid_step(const std::vector<Point>& centers) {
    if (centers.size() == 1) return 1; // Avoid zero spatial weight on tiny masks.
    double row = 0, col = 0;
    for (std::size_t k = 0; k < centers.size(); ++k) {
        double closest = std::numeric_limits<double>::infinity();
        std::size_t neighbor = k;
        for (std::size_t j = 0; j < centers.size(); ++j) if (j != k) {
            const double d = squared_distance(centers[k], centers[j]);
            if (d < closest) { closest = d; neighbor = j; }
        }
        row += std::abs(centers[k].row - centers[neighbor].row);
        col += std::abs(centers[k].col - centers[neighbor].col);
    }
    return static_cast<float>(std::max(row, col) / centers.size());
}

std::array<int, 2> search_steps(int rows, int cols, std::size_t clusters) {
    // regular_grid on (1, rows, cols), specialized to a 2-D metric raster.
    if (static_cast<std::size_t>(rows) * cols <= clusters) return {1, 1};
    const double side = std::sqrt(static_cast<double>(rows) * cols / clusters);
    double row_step = side, col_step = side;
    if (rows < side) { row_step = rows; col_step = static_cast<double>(cols) / clusters; }
    if (cols < side) { col_step = cols; row_step = static_cast<double>(rows) / clusters; }
    return {std::max(1, static_cast<int>(std::nearbyint(row_step))),
            std::max(1, static_cast<int>(std::nearbyint(col_step)))};
}

Labels iterate_slic(const Samples& data, std::vector<std::vector<float>>& centers, float step,
                    bool spatial_only, const SlicTuning& tuning) {
    Labels labels(data.rows, data.cols);
    const auto window = search_steps(data.rows, data.cols, centers.size());
    const float spatial_weight = 1.0f / (step * step);
    std::vector<float> distances(labels.values.size());
    for (int iteration = 0; iteration < tuning.iterations; ++iteration) {
        std::fill(distances.begin(), distances.end(), std::numeric_limits<float>::infinity());
        for (std::size_t k = 0; k < centers.size(); ++k) {
            const auto& center = centers[k];
            const int row_begin = static_cast<int>(std::max(0.0f, center[0] - static_cast<float>(tuning.window_steps) * window[0]));
            const int row_end = static_cast<int>(std::min(static_cast<float>(data.rows), center[0] + static_cast<float>(tuning.window_steps) * window[0] + 1));
            const int col_begin = static_cast<int>(std::max(0.0f, center[1] - static_cast<float>(tuning.window_steps) * window[1]));
            const int col_end = static_cast<int>(std::min(static_cast<float>(data.cols), center[1] + static_cast<float>(tuning.window_steps) * window[1] + 1));
            for (int r = row_begin; r < row_end; ++r) for (int c = col_begin; c < col_end; ++c) {
                const auto i = labels.index(r, c);
                if (!data.valid[i]) continue;
                const float dr = center[0] - r, dc = center[1] - c;
                float distance = (dr * dr + dc * dc) * spatial_weight;
                if (!spatial_only) {
                    float feature_distance = 0;
                    for (std::size_t channel = 0; channel < data.channels; ++channel) {
                        const float delta = data.values[i * data.channels + channel] - center[channel + 2];
                        feature_distance += delta * delta;
                    }
                    distance += feature_distance;
                }
                if (distance < distances[i]) { distances[i] = distance; labels.values[i] = static_cast<int>(k + 1); }
            }
        }
        std::vector<std::vector<float>> sums(centers.size(), std::vector<float>(data.channels + 2, 0));
        std::vector<int> counts(centers.size(), 0);
        for (std::size_t i = 0; i < labels.values.size(); ++i) if (data.valid[i] && labels.values[i] > 0) {
            const auto k = static_cast<std::size_t>(labels.values[i] - 1);
            ++counts[k];
            sums[k][0] += static_cast<float>(i / data.cols);
            sums[k][1] += static_cast<float>(i % data.cols);
            for (std::size_t c = 0; c < data.channels; ++c) sums[k][c + 2] += data.values[i * data.channels + c];
        }
        for (std::size_t k = 0; k < centers.size(); ++k) {
            // The upstream kernel divides empty centroids by zero. Keeping the
            // last finite centroid avoids undefined float-to-index conversion.
            if (!counts[k]) continue;
            for (std::size_t c = 0; c < sums[k].size(); ++c)
                centers[k][c] = static_cast<float>(static_cast<double>(sums[k][c]) / counts[k]);
        }
    }
    // A detached piece of support can be outside every centroid's search window.
    // Do not pull a distant centroid across nodata. Mark the missed pixels only
    // after the final iteration: the connectivity pass splits that marker into
    // local, size-bounded pieces, just as it does for ordinary centroid labels.
    if (!spatial_only) {
        const int missed = static_cast<int>(centers.size()) + 1;
        for (std::size_t i = 0; i < labels.values.size(); ++i)
            if (data.valid[i] && !labels.values[i]) labels.values[i] = missed;
    }
    return labels;
}

Labels enforce_connectivity(const Labels& source, int minimum_size, int maximum_size) {
    Labels result(source.rows, source.cols);
    int next_label = 1;
    const std::array<std::array<int, 2>, 4> neighbors{{{0, 1}, {0, -1}, {1, 0}, {-1, 0}}};
    std::vector<std::size_t> queue;
    queue.reserve(maximum_size);
    // Stable raster/BFS order and tie handling matter: changing them can select
    // a different neighbor when absorbing a small disconnected component.
    for (std::size_t start = 0; start < source.values.size(); ++start) {
        if (!source.values[start] || result.values[start]) continue;
        queue.assign(1, start);
        result.values[start] = next_label;
        int adjacent = next_label;
        for (std::size_t visited = 0; visited < queue.size() && queue.size() < static_cast<std::size_t>(maximum_size); ++visited) {
            const int row = static_cast<int>(queue[visited] / source.cols), col = static_cast<int>(queue[visited] % source.cols);
            for (const auto& offset : neighbors) {
                const int r = row + offset[0], c = col + offset[1];
                if (r < 0 || c < 0 || r >= source.rows || c >= source.cols) continue;
                const auto i = source.index(r, c);
                if (source.values[i] == source.values[start] && result.values[i] == 0) {
                    result.values[i] = next_label;
                    queue.push_back(i);
                    if (queue.size() >= static_cast<std::size_t>(maximum_size)) break;
                } else if (result.values[i] > 0 && result.values[i] != next_label) adjacent = result.values[i];
            }
        }
        // An undersized island with no assigned neighbour owns its ID; reusing
        // it for the next island would join two disconnected pieces numerically.
        if (queue.size() < static_cast<std::size_t>(minimum_size) && adjacent != next_label) {
            for (auto i : queue) result.values[i] = adjacent;
        } else ++next_label;
    }
    return result;
}
} // namespace

Labels::Labels(int row_count, int col_count) : rows(row_count), cols(col_count) {
    if (rows < 2 || cols < 2) throw std::invalid_argument("Labels require at least 2 by 2 cells");
    const auto size = static_cast<std::size_t>(rows) * cols;
    if (size > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
        throw std::invalid_argument("Label raster exceeds int32 indexing limit");
    values.resize(size, 0);
}

std::size_t Labels::index(int row, int col) const { return static_cast<std::size_t>(row) * cols + col; }

void validate(const Labels& labels) {
    if (labels.rows < 2 || labels.cols < 2 || labels.values.size() != static_cast<std::size_t>(labels.rows) * labels.cols)
        throw std::invalid_argument("Inconsistent label raster dimensions");
    for (auto id : labels.values) if (id < 0) throw std::invalid_argument("Negative region ID");
}

void validate(const SegmentationSettings& s, double cell) {
    validate_tuning(s.tuning);
    if (!std::isfinite(cell) || cell <= 0 || !std::isfinite(s.swath_m) || s.swath_m <= 0 ||
        !std::isfinite(s.compactness) || s.compactness < 1e-6 || s.compactness > 1e6 ||
        s.channels.empty() || s.channels.size() > 6 || s.border_crop_cells < 0 || s.border_crop_cells > 10000 ||
        !std::isfinite(s.consensus_fraction) || s.consensus_fraction < 0 || s.consensus_fraction > 1)
        throw std::invalid_argument("Invalid SLIC scale, compactness, channels, crop or consensus settings");
    const double target_cells = std::pow(s.swath_m / cell, 2);
    if (!std::isfinite(target_cells))
        throw std::invalid_argument("SLIC physical patch scale overflows the cell-count calculation");
    auto sorted = s.channels;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
        throw std::invalid_argument("Duplicate SLIC channels would implicitly change feature weights");
    for (const auto& name : sorted) (void)channel(Features{}, name);
}

Labels masked_slic(const Features& features, double cell_m, const SegmentationSettings& settings) {
    validate(settings, cell_m);
    const auto data = normalize_features(features, settings);
    const double target = std::max(double(settings.tuning.minimum_patch_cells), std::floor(std::pow(settings.swath_m / cell_m, 2)));
    const auto valid_count = data.coordinates.size();
    const auto requested = std::max<std::size_t>(settings.tuning.minimum_centroids, std::min<std::size_t>(std::max(1.0, std::floor(valid_count / target)), valid_count / settings.tuning.minimum_cells_per_centroid));
    const auto count = std::min(valid_count, requested);
    if (count > maximum_centroids || valid_count > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
        throw std::invalid_argument("SLIC exceeds the documented centroid or raster implementation limit");
    const auto initial = initial_centroids(data, count, settings.tuning);
    std::vector<std::vector<float>> centers(count, std::vector<float>(data.channels + 2, 0));
    for (std::size_t k = 0; k < count; ++k) { centers[k][0] = initial[k].row; centers[k][1] = initial[k].col; }
    const float step = centroid_step(initial);
    if (!(step > 0) || !std::isfinite(step)) throw std::runtime_error("Degenerate SLIC centroid spacing");
    (void)iterate_slic(data, centers, step, true, settings.tuning);
    const auto assigned = iterate_slic(data, centers, step, false, settings.tuning);
    const double mean_size = static_cast<double>(valid_count) / count;
    // No component can contain more supported cells than the map.
    auto component_size = [&](double factor) {
        return static_cast<int>(std::min(double(valid_count), factor * mean_size));
    };
    return enforce_connectivity(assigned, component_size(settings.tuning.min_component_factor),
                                std::max(1, component_size(settings.tuning.max_component_factor)));
}

} // namespace offline::terrain
