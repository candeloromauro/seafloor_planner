#include "offline/planar_route.hpp"
#include <algorithm>
#include <stdexcept>

namespace offline::route {
XY direction_degrees(double heading) {
    if (!std::isfinite(heading))
        throw std::invalid_argument("Nonfinite heading");
    double degrees = std::fmod(heading, 360.);
    if (degrees < 0)
        degrees += 360.;
    if (degrees == 0 || degrees == 360)
        return {1, 0};
    if (degrees == 90)
        return {0, 1};
    if (degrees == 180)
        return {-1, 0};
    if (degrees == 270)
        return {0, -1};
    if (degrees > 180)
        return -1 * direction((degrees - 180) * pi / 180);
    return direction(degrees * pi / 180);
}

XY unit(XY a) {
    const double n = norm(a);
    if (!std::isfinite(n) || n < 1e-10)
        throw std::invalid_argument("Invalid planar direction");
    return (1 / n) * a;
}
Curve Curve::straight(XY p, XY q) {
    const double distance = norm(q - p);
    if (!std::isfinite(distance))
        throw std::domain_error("Nonfinite straight endpoints");
    return {p, q, angle(q - p), 0, 0, 0, distance, 0};
}
Curve Curve::fermat(XY p, XY q, double h, double turn) {
    const double a = std::abs(turn), d = norm(q - p);
    if (!(a > 1e-10 && a < tau && d > 1e-9) || !std::isfinite(d) || !std::isfinite(h) ||
        norm(q - p - d * direction(h + turn / 2)) > 1e-7 * std::max(1., d))
        throw std::domain_error("Fermat endpoints do not meet the tangent-bisector condition");
    // Each half turns through a/2: theta + atan(2 theta) is strictly increasing.
    double lo = 0, hi = a / 2;
    for (int i = 0; i < 54; ++i) {
        double m = (lo + hi) / 2;
        if (m + std::atan(2 * m) < a / 2)
            lo = m;
        else
            hi = m;
    }
    const double theta = (lo + hi) / 2, u = std::sqrt(theta),
                 scale = d / (2 * u * std::cos(theta - a / 2));
    // Sixteen-point Gauss-Legendre quadrature of sqrt(1+4u^4) on each half.
    constexpr double nodes[] = {.09501250983763744, .2816035507792589, .4580167776572274,
                                .6178762444026438,  .755404408355003,  .8656312023878318,
                                .9445750230732326,  .9894009349916499};
    constexpr double weights[] = {.1894506104550685,  .1826034150449236,  .16915651939500254,
                                  .14959598881657673, .12462897125553387, .09515851168249278,
                                  .06225352393864789, .027152459411754095};
    double sum = 0;
    for (int i = 0; i < 8; ++i)
        for (double sign : {-1., 1.}) {
            const double v = 0.5 * u * (1 + sign * nodes[i]);
            sum += weights[i] * std::sqrt(1 + 4 * v * v * v * v);
        }
    const double peak = std::min(u, std::pow(std::sqrt(7.) / 2 - 1.25, .25)), v4 = std::pow(peak, 4);
    return {p,
            q,
            h,
            turn,
            scale,
            u,
            scale * u * sum,
            2 * peak * (3 + 4 * v4) / (scale * std::pow(1 + 4 * v4, 1.5))};
}
XY Curve::at(double f) const {
    if (!(f >= 0 && f <= 1))
        throw std::invalid_argument("Curve fraction outside [0,1]");
    if (f == 0)
        return start;
    if (stationary_yaw)
        return start;
    if (f == 1)
        return end;
    if (sweep == 0)
        return start + f * (end - start);
    const double u = 2 * u_max * std::min(f, 1 - f), delta = std::copysign(u * u, sweep);
    return f <= .5 ? start + (scale * u) * direction(heading + delta)
                   : end - (scale * u) * direction(heading + sweep - delta);
}
std::vector<XY> Curve::sample(double step) const {
    if (!(step > 0) || !std::isfinite(step))
        throw std::invalid_argument("Invalid curve sampling step");
    if (stationary_yaw)
        return {start};
    if (sweep == 0)
        return {start, end}; // The whole connecting chord is tested, not just its endpoints.
    const double n =
        std::max({2., std::ceil(u_max * scale * std::sqrt(1 + 4 * std::pow(u_max, 4)) / step),
                  std::ceil(6 * u_max * u_max / (5 * pi / 180))});
    if (!(n < 500000))
        throw std::invalid_argument("Curve exceeds the sampling budget");
    const int count = 2 * static_cast<int>(n);
    std::vector<XY> points;
    points.reserve(count + 1);
    for (int i = 0; i <= count; ++i)
        points.push_back(at(double(i) / count));
    return points;
}
double length(const Link &link) {
    double v = 0;
    for (const auto &c : link)
        v += c.length;
    return v;
}
} // namespace offline::route
