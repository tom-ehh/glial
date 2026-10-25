#include <glial/utils.h>


std::mt19937& utils::rng() {
    static std::mt19937 engine{std::random_device{}()};
    return engine;
}

void utils::seed(std::mt19937::result_type s) {
    rng().seed(s);
}

double utils::getRandom(double min, double max) {
    return std::uniform_real_distribution<double>(min, max)(rng());
}

std::size_t utils::randomIndex(std::size_t n) {
    return std::uniform_int_distribution<std::size_t>(0, n - 1)(rng());
}
