/*! \file rng.hpp
 *  \brief Portable pseudo-random helpers (roadmap issue 02).
 *
 * The C++ standard fully specifies std::mt19937_64 (same sequence everywhere) but NOT
 * std::shuffle nor std::uniform_int_distribution, whose algorithms differ between
 * libstdc++, libc++ and MSVC. Everything random in Directed Louvain therefore goes through
 * the two functions below, so that a given seed gives the same result on every platform.
 */
#ifndef RNG_HPP
#define RNG_HPP

#include <chrono>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

namespace dl {

typedef std::mt19937_64 rng_t;

//! Uniform integer in [0, n) (n > 0), unbiased (rejection sampling), platform independent
inline uint64_t bounded_random(rng_t &rng, uint64_t n) {
    // Largest multiple of n that fits in the generator range: values above it are rejected
    const uint64_t limit = UINT64_MAX - (UINT64_MAX % n);
    uint64_t x;
    do {
        x = rng();
    } while (x >= limit);
    return x % n;
}

//! Fisher-Yates shuffle, platform independent (unlike std::shuffle)
template <typename T>
void portable_shuffle(std::vector<T> &v, rng_t &rng) {
    for (size_t i = v.size(); i > 1; --i) {
        size_t j = static_cast<size_t>(bounded_random(rng, i));
        std::swap(v[i - 1], v[j]);
    }
}

//! Seed drawn when the user does not provide one (reported so that the run can be replayed)
inline uint64_t draw_seed() {
    std::random_device device;
    uint64_t seed = (static_cast<uint64_t>(device()) << 32) ^ device();
    seed ^= static_cast<uint64_t>(std::chrono::high_resolution_clock::now().time_since_epoch().count());
    return seed;
}

} // namespace dl

#endif // RNG_HPP
