#include "offline/planar_route.hpp"
#include <algorithm>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace offline::route {
namespace {
using Order = std::vector<int>; // 2*i: forward strip i, 2*i+1: reversed strip i.
constexpr double inf = std::numeric_limits<double>::infinity();

// For each subset of strips, retain the cheapest route from the gate ending
// in each oriented strip. Strip lengths cancel because every tour visits each
// exactly once. The gate links, including the final return, must still exist.
template <class Cost> Order exact_closed_order(int strips, Cost edge) {
    const int states = 2 * strips, gate = states;
    const int all = (1 << strips) - 1;
    const auto index = [states](int mask, int end) { return mask * states + end; };
    std::vector<double> least((all + 1) * states, inf);
    std::vector<int> predecessor(least.size(), -1);
    for (int end = 0; end < states; ++end)
        least[index(1 << (end / 2), end)] = edge(gate, end);

    for (int mask = 1; mask < all; ++mask) {
        for (int end = 0; end < states; ++end) {
            const double prefix = least[index(mask, end)];
            if (!std::isfinite(prefix))
                continue;
            for (int next = 0; next < states; ++next) {
                const int bit = 1 << (next / 2);
                if (mask & bit)
                    continue;
                const int slot = index(mask | bit, next);
                const double trial = prefix + edge(end, next);
                if (trial < least[slot]) {
                    least[slot] = trial;
                    predecessor[slot] = end;
                }
            }
        }
    }
    double best = inf;
    int last = -1;
    for (int end = 0; end < states; ++end) {
        const double closed = least[index(all, end)] + edge(end, gate);
        if (closed < best) {
            best = closed;
            last = end;
        }
    }
    if (last < 0)
        return {};
    Order order(strips);
    int mask = all;
    for (int i = strips - 1; i >= 0; --i) {
        order[i] = last;
        const int prev = predecessor[index(mask, last)];
        mask ^= 1 << (last / 2);
        last = prev;
    }
    return order;
}

void reverse_section(Order &order, int i, int j) {
    std::reverse(order.begin() + i, order.begin() + j + 1);
    for (int k = i; k <= j; ++k)
        order[k] ^= 1;
}
template <class Cost> bool improve_reversals(Order &order, Cost cost, double tolerance, bool relocate) {
    Order best = order;
    const auto initial = cost(best);
    auto score = initial;
    auto consider = [&](Order trial) {
        const double v = cost(trial);
        if (v < score - tolerance) {
            score = v;
            best = std::move(trial);
        }
    };
    int n = int(order.size());
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            auto trial = order;
            reverse_section(trial, i, j);
            consider(std::move(trial));
        }
        if (relocate)
            for (int j = 0; j < n; ++j)
                for (int flip : {0, 1}) {
                    auto trial = order;
                    trial.erase(trial.begin() + i);
                    trial.insert(trial.begin() + j, order[i] ^ flip);
                    consider(std::move(trial));
                }
    }
    if (score >= initial - tolerance)
        return false;
    order = std::move(best);
    return true;
}
} // namespace

std::vector<Leg> closed_route(const std::vector<Line> &lines, Pose gate, const Options &o,
                              const Inside &inside, const std::vector<XY> &vias,
                              SequenceMethod *method) {
    validate(o);
    gate.tangent = unit(gate.tangent);
    if (!std::isfinite(gate.point.x) || !std::isfinite(gate.point.y))
        throw std::invalid_argument("Invalid gate");
    if (lines.empty() || lines.size() > 250)
        throw std::invalid_argument("Closed-route search supports 1..250 clipped strips");
    const int n = int(lines.size()), gate_id = 2 * n;
    std::vector<Pose> start, end;
    for (auto line : lines) {
        XY t = unit(line.end - line.start);
        start.push_back({line.start, t});
        end.push_back({line.end, t});
        start.push_back({line.end, -1 * t});
        end.push_back({line.start, -1 * t});
    }
    start.push_back(gate);
    end.push_back(gate);
    std::map<std::pair<int, int>, std::optional<Link>> cache;
    auto link = [&](int a, int b) -> const std::optional<Link> & {
        auto [it, fresh] = cache.try_emplace({a, b});
        if (fresh)
            it->second = connect(end[a], start[b], o, inside, vias);
        return it->second;
    };
    std::vector<double> costs((gate_id + 1) * (gate_id + 1), inf);
    auto cost = [&](int a, int b) -> double & { return costs[a * (gate_id + 1) + b]; };
    auto add = [&](int a, int b) {
        const auto &l = link(a, b);
        cost(a, b) = l ? length(*l) : inf;
    };
    auto distance = [&](int a, int b) { return norm(end[a].point - start[b].point); };
    auto total = [&](const Order &route, auto edge) {
        double result = edge(gate_id, route.front()) + edge(route.back(), gate_id);
        for (std::size_t k = 1; k < route.size(); ++k)
            result += edge(route[k - 1], route[k]);
        return result; // Every candidate uses all strips exactly once: their lengths cancel.
    };
    // Seed the search with an inexpensive closed tour (Euclidean connectors).
    Order geometric;
    std::set<int> remaining;
    for (int i = 0; i < n; ++i)
        remaining.insert(i);
    while (!remaining.empty()) {
        int prev = geometric.empty() ? gate_id : geometric.back(), best = -1;
        double d = inf;
        for (int i : remaining)
            for (int state : {2 * i, 2 * i + 1})
                if (distance(prev, state) < d) {
                    best = state;
                    d = distance(prev, state);
                }
        geometric.push_back(best);
        remaining.erase(best / 2);
    }
    for (int p = 0; p < o.tuning.seed_improvement_passes && improve_reversals(
                                  geometric, [&](auto &v) { return total(v, distance); }, 1e-8, false);
         ++p) {
    }

    // Use both directions of each nearby strip. The old feasible seed and
    // original consecutive strips stay eligible even across the sparse graph.
    for (int a = 0; a < 2 * n; ++a) {
        add(gate_id, a);
        add(a, gate_id);
        std::vector<int> ids;
        for (int j = 0; j < n; ++j)
            if (j != a / 2)
                ids.push_back(j);
        auto nearest = [&](int j) { return std::min(distance(a, 2 * j), distance(a, 2 * j + 1)); };
        std::stable_sort(ids.begin(), ids.end(), [&](int i, int j) { return nearest(i) < nearest(j); });
        ids.resize(std::min(ids.size(), std::size_t(o.neighbors)));
        if (a / 2 > 0)
            ids.push_back(a / 2 - 1);
        if (a / 2 + 1 < n)
            ids.push_back(a / 2 + 1);
        for (int j : ids) {
            add(a, 2 * j);
            add(a, 2 * j + 1);
        }
    }
    for (int i = 1; i < n; ++i)
        add(geometric[i - 1], geometric[i]);
    Order best(n);
    for (int i = 0; i < n; ++i)
        best[i] = 2 * i;
    auto score = [&](const Order &v) { return total(v, cost); };
    if (score(geometric) < score(best))
        best = geometric;
    for (int first = 0; first < 2 * n; ++first) {
        if (!std::isfinite(cost(gate_id, first)))
            continue;
        Order trial{first};
        std::vector<bool> used(n);
        used[first / 2] = true;
        while (int(trial.size()) < n) {
            int chosen = -1;
            double d = inf;
            for (int b = 0; b < 2 * n; ++b)
                if (!used[b / 2] && cost(trial.back(), b) < d) {
                    d = cost(trial.back(), b);
                    chosen = b;
                }
            if (chosen < 0)
                break;
            used[chosen / 2] = true;
            trial.push_back(chosen);
        }
        if (int(trial.size()) == n && score(trial) < score(best))
            best = trial;
    }
    SequenceMethod used = SequenceMethod::heuristic;
    if (!std::isfinite(score(best))) {
        if (n > o.tuning.exact_fallback_max_strips)
            throw std::runtime_error(
                "Heuristic search found no closed tour; mission feasibility is undetermined");
        // A neighbour limit is only a speed-up for the heuristic. For a small
        // failed mission, evaluate all directed pairs using the same connectors.
        for (int a = 0; a < gate_id; ++a)
            for (int b = 0; b < gate_id; ++b)
                if (a / 2 != b / 2)
                    add(a, b);
        best = exact_closed_order(n, cost);
        if (best.empty())
            throw std::runtime_error("No closed tour exists on the evaluated connector graph; "
                                     "other paths may exist outside this connector model");
        used = SequenceMethod::exact_fallback;
    } else {
        for (int p = 0; p < o.passes && improve_reversals(best, score, 1e-7, true); ++p) {
        }
        // Also consider reversing the entire sequenced group, including links
        // not yet evaluated in the sparse graph.
        Order reversed = best;
        reverse_section(reversed, 0, n - 1);
        for (int i = 1; i < n; ++i)
            add(reversed[i - 1], reversed[i]);
        if (score(reversed) < score(best) - 1e-7)
            best = reversed;
    }
    // A short tour is not a valid survey if a direction flip or relocation
    // dropped a strip, or assigned both directions of the same strip.
    std::vector<bool> visited(n);
    if (best.size() != lines.size())
        throw std::logic_error("Incomplete survey inventory");
    for (int state : best) {
        if (state < 0 || state >= 2 * n || visited[state / 2])
            throw std::logic_error("Invalid or duplicate survey strip");
        visited[state / 2] = true;
    }
    std::vector<Leg> route;
    int prev = gate_id;
    for (int state : best) {
        for (const auto &c : *link(prev, state))
            route.push_back({prev == gate_id ? "transfer" : "turn", c});
        route.push_back({"survey", Curve::straight(start[state].point, end[state].point)});
        prev = state;
    }
    for (const auto &c : *link(prev, gate_id))
        route.push_back({"return", c});
    if (method)
        *method = used;
    return route;
}
} // namespace offline::route
