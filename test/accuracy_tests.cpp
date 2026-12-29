// Tests the accuracy of the approximations, by comparing calculations with orbits
// at full precision.

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"

#undef NDEBUG
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>

using namespace std::literals::chrono_literals;

namespace {
constexpr int size = 30;

template <typename Fn> void for_each_point(Fn fn) {
  std::atomic<int> next = 0;
  std::vector<std::thread> threads;
  for (int t = 0; t < 4; ++t)
    threads.emplace_back([&] {
      for (int i; (i = next++) < size * size;)
        fn(i, i % size, i / size);
    });
  for (auto &t : threads)
    t.join();
}

// Calculates the same value as the fractal, without any approximations
template <int N>
double exact_depth(const fractals::view_coords &coords, int x, int y) {
  using Real = numbers::high_precision_real<256>;
  auto [cx, cy] = coords.map_point(size, size, x, y);
  auto orbit =
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<N>>(
          std::complex<Real>{Real{cx}, Real{cy}});
  for (int i = 0;; ++i, ++orbit) {
    const std::complex<double> z{(*orbit).real().to_double(),
                                 (*orbit).imag().to_double()};
    const double norm = numbers::norm(z);
    if (norm > 65536)
      return i + 1 - std::log2(std::log2(norm)) / std::log2(N);
    if (i >= coords.max_iterations)
      return 0;
  }
}

// `max_wrong` allows for chaotic points, which are sensitive to rounding
template <int N>
void test(const char *name, const fractals::fractal &fractal, const char *x,
          const char *y, const char *r, int max_iterations, double max_wrong) {
  fractals::view_coords coords;
  std::stringstream(x) >> coords.x;
  std::stringstream(y) >> coords.y;
  std::stringstream(r) >> coords.r;
  coords.max_iterations = max_iterations;

  std::vector<double> expected(size * size);
  for_each_point(
      [&](int i, int x, int y) { expected[i] = exact_depth<N>(coords, x, y); });

  for (bool bilinear : {false, true}) {
    std::atomic<bool> stop = false;
    auto factory = fractal.create();
    factory->enable_bilinear(bilinear);
    auto calculation = factory->create(coords, size, size, stop);
    // Wait for the secondary reference orbits, which skip more iterations
    std::this_thread::sleep_for(100ms);
    std::atomic<int> wrong = 0;
    for_each_point([&](int i, int x, int y) {
      if (!(std::abs(calculation->calculate(x, y) - expected[i]) <= 0.01))
        ++wrong;
    });
    std::cout << name << (bilinear ? " with" : " without")
              << " bilinear approximation: " << wrong << " wrong" << std::endl;
    assert(wrong <= max_wrong * size * size);
  }
}
} // namespace

int main() {
  test<2>(
        "Hairball", mandelbrot_fractal,
        "-1.40457941630922535178",
        "-0.00066024881388888169",
        "7.126e-18", 3259, 0.05);
  test<2>(
        "Mech", mandelbrot_fractal,
        "-0.56973917805030907432381",
        "0.63573327481760540268984",
        "3.426e-20", 12292, 0.05);
  test<2>(
        "Swirls", mandelbrot_fractal,
        "-0.46535212402487444298582695279197932396",
        "-0.55030230775285487965251552923883719052",
        "5.247e-35", 18126, 0.05);
  test<2>(
        "Firetrap", mandelbrot_fractal,
        "-0.654651981331164008096166504484595007048403287",
        "-0.447393878921614142990693407207208085554169980",
        "2.923e-42", 17430, 0.05);
  test<3>(
        "Cubic Julia 2", mandelbrot3_fractal,
        "-0.635435620529585421380123572598578",
        "0.499997157502203682410015621720078",
        "9.517e-31", 50767, 0.05);
  test<7>(
        "Butterfly", mandelbrot7_fractal,
        "-0.721465074259124706809952",
        "0.564298230516405103726782",
        "3.661e-21", 77565, 0.05);
}
