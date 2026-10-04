#ifndef UTILS_H
#define UTILS_H

#include <cstddef>
#include <functional>

namespace utils {
    double getRandom(float min = -2.0, float max = 2.0);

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
