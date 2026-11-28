#pragma once

#include "offline/tuning.hpp"
#include <QJsonObject>
#include <type_traits>

namespace offline {
// An absent group (older profiles) or omitted field uses the typed default.
// Misspellings and explicit nulls are errors. Return the effective values so
// manifests can reproduce a run even when the input was a partial override.
template <class Group> QJsonObject resolve_tuning(QJsonValue input, Group &values) {
    if (!input.isUndefined() && !input.isObject())
        throw std::invalid_argument("Expected a tuning object");
    auto remaining = input.toObject();
    QJsonObject resolved;
    values.fields([&](const char *key, auto &value, double low, double high) {
        using T = std::decay_t<decltype(value)>;
        if (remaining.contains(key)) {
            const auto item = remaining.take(key);
            if constexpr (std::is_same_v<T, bool>) {
                if (!item.isBool())
                    throw std::invalid_argument(std::string("Expected boolean: ") + key);
                value = item.toBool();
            } else {
                const double n = item.toDouble();
                if (!item.isDouble() || !std::isfinite(n) || n < low || n > high ||
                    (std::is_integral_v<T> && std::floor(n) != n))
                    throw std::invalid_argument(std::string("Invalid tuning value: ") + key);
                value = static_cast<T>(n);
            }
        }
        resolved[key] = value;
    });
    if (!remaining.isEmpty())
        throw std::invalid_argument("Unknown tuning parameter: " + remaining.keys().first().toStdString());
    validate_tuning(values);
    return resolved;
}
} // namespace offline
