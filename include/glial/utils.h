#ifndef UTILS_H
#define UTILS_H

#include <cstddef>
#include <functional>
#include <random>

namespace utils {
    // Shared engine behind every random draw; not thread-safe
    std::mt19937& rng();
    void seed(std::mt19937::result_type s);

    double getRandom(double min, double max); // uniform in [min, max)
    std::size_t randomIndex(std::size_t n);   // uniform in [0, n), n > 0

    struct PairHash {
        std::size_t operator()(const std::pair<int, int>& p) const {
            // Get hash values for both components
            std::size_t h1 = std::hash<int>{}(p.first);
            std::size_t h2 = std::hash<int>{}(p.second);

            // Combine the hash values using bitwise operations
            return h1 ^ (h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2));
        }
    };
}

#endif //UTILS_H
