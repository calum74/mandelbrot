// Compares the quadratic and Karatsuba algorithms at various sizes. Use this to
// choose karatsuba_threshold and high_mul_karatsuba_threshold, and to compare
// 3 squares with 2 multiplications for use_high_square().

#include "numbers/limb_arithmetic.hpp"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

using namespace numbers::detail;

// Returns the fastest time in nanoseconds
template <typename Fn> double measure(Fn fn) {
  using clock = std::chrono::steady_clock;
  const int repeat = 200;
  double best = 1e100;
  for (int i = 0; i < 50; ++i) {
    auto start = clock::now();
    for (int j = 0; j < repeat; ++j)
      fn();
    std::chrono::duration<double, std::nano> t = clock::now() - start;
    best = std::min(best, t.count() / repeat);
  }
  return best;
}

int main() {
  std::mt19937_64 rng;
  volatile limb sink;

  std::cout << "Times in ns. 'Full' is the entire product, 'High' is the top half"
               " as used by high_precision_real\n"
            << " Limbs    Bits  Full:quadratic  Full:Karatsuba  High:quadratic"
               "  High:Karatsuba  High:square\n"
            << std::fixed << std::setprecision(0);

  for (int n : {8, 12, 16, 17, 20, 22, 24, 26, 28, 33, 49, 65, 129, 257}) {
    std::vector<limb> a(n), b(n), r(2 * n), scratch(8 * n + 64);
    for (int i = 0; i < n; ++i) {
      a[i] = rng();
      b[i] = rng();
    }

    auto time = [&](auto fn) {
      return measure([&] {
        ++a[0]; // Make sure that the work can't be hoisted out of the loop
        fn();
        sink = r[n];
      });
    };

    // Use Karatsuba for at least one level
    int threshold = std::min(n, karatsuba_threshold);

    std::cout << std::setw(6) << n << std::setw(8) << 64 * (n - 1)
              << std::setw(16) << time([&] {
                   schoolbook_mul(r.data(), a.data(), b.data(), n);
                 })
              << std::setw(16) << time([&] {
                   karatsuba_mul(r.data(), a.data(), b.data(), n,
                                 scratch.data(), threshold);
                 })
              << std::setw(16) << time([&] {
                   high_mul(r.data(), a.data(), b.data(), n, 0, scratch.data());
                 })
              << std::setw(16) << time([&] {
                   high_mul(r.data(), a.data(), b.data(), n, 2 * n / 3,
                            scratch.data());
                 })
              << std::setw(13) << time([&] {
                   high_square(r.data(), a.data(), n);
                 })
              << "\n";
  }
}
