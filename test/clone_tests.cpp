// Tests finding shallower clones of a view.
//
// Run with a directory name to write the images there.

#include "animated_renderer.hpp"
#include "calculation_metrics.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "shallow_clone.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <fstream>
#include <future>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr int size = 240;
using image = std::vector<double>;

struct example {
  const char *name;
  int power;
  const char *x, *y, *r;
  int iterations;
};

const example examples[] = {
    {"Hairball", 2, "-1.40457941630922535178", "-0.00066024881388888169",
     "7.126e-18", 3259},
    {"Untitled 5", 2, "-1.768534912655296681276669575288151909",
     "0.003238612298963392406449390944502121069", "7.4e-21", 1500},
    {"Nested Julias", 2, "-1.18747328259617150199",
     "-0.3042116636656827960577", "1.0e-11", 2060},
    {"Myosis 2", 2,
     "-1.7685349126552966812766707704232787739755234828804185844454478507",
     "0.0032386122989633924064054922316886604894171641045772280014581968",
     "3.02e-61", 4038},
};

fractals::view_coords get_coords(const example &e) {
  fractals::view_parameters params;
  params.x = e.x;
  params.y = e.y;
  params.r = e.r;
  params.max_iterations = e.iterations;
  return params;
}

image render(const fractals::view_coords &c, int power) {
  std::atomic<bool> stop = false;
  auto calculation = (power == 3 ? mandelbrot3_fractal : mandelbrot_fractal)
                         .create()
                         ->create(c, size, size, stop);
  image result(size * size);
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x)
      result[y * size + x] = calculation->calculate(x, y);
  return result;
}

void write(const std::string &filename, const image &a) {
  std::vector<double> sorted;
  for (double d : a)
    if (d > 0)
      sorted.push_back(d);
  std::sort(sorted.begin(), sorted.end());
  std::ofstream f(filename, std::ios::binary);
  f << "P5 " << size << ' ' << size << " 255\n";
  for (double d : a) {
    auto rank = std::lower_bound(sorted.begin(), sorted.end(), d);
    f.put(d > 0 ? 255.0 * (rank - sorted.begin()) / sorted.size() : 0);
  }
}

// The correlation between the depths of two images. Averages over small areas because depth is noisy.
double correlation(const image &a, const image &b) {
  auto average = [](const image &i, int x, int y) {
    double total = 0;
    int cx = size / 2 + x, cy = size / 2 - y;
    for (int dy = -2; dy <= 2; ++dy)
      for (int dx = -2; dx <= 2; ++dx)
        total += i[(cy + dy) * size + cx + dx];
    return total / 25;
  };

  double n = 0, sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
  for (int y = -110; y <= 110; y += 3)
    for (int x = -110; x <= 110; x += 3) {
      if (x * x + y * y > 110 * 110)
        continue;
      double p = average(a, x, y), q = average(b, x, y);
      ++n, sa += p, sb += q, saa += p * p, sbb += q * q, sab += p * q;
    }
  return (n * sab - sa * sb) /
         std::sqrt((n * saa - sa * sa) * (n * sbb - sb * sb));
}

// Returns a description of the results
std::string test_example(const example &e, const std::string &directory) {
  std::stringstream out;
  auto coords = get_coords(e);
  auto original = render(coords, e.power);
  if (!directory.empty())
    write(directory + "/" + e.name + " 0.pgm", original);

  // Clones of clones
  for (int i = 1; i <= 3; ++i) {
    std::atomic<bool> stop = false;
    auto start = std::chrono::steady_clock::now();
    auto clone = fractals::find_shallow_clone(coords, e.power, stop);
    std::chrono::duration<double> time =
        std::chrono::steady_clock::now() - start;
    out << e.name << ' ' << i << ": ";
    assert(clone);
    assert(clone->scale > 1 && clone->skipped > 0);
    assert(coords.r < clone->coords.r);
    auto copy = render(clone->coords, e.power);
    if (!directory.empty())
      write(directory + "/" + e.name + " " + std::to_string(i) + ".pgm", copy);
    // The images are superimposed
    double similarity = correlation(original, copy);
    assert(similarity > 0.7);

    // The colours match if the depths differ by the offset
    int offset = clone->coords.depth_offset - coords.depth_offset;
    std::vector<double> differences;
    for (int k = 0; k < size * size; ++k)
      if (original[k] > 0 && copy[k] > 0)
        differences.push_back(original[k] - copy[k]);
    std::sort(differences.begin(), differences.end());
    double median = differences[differences.size() / 2];
    assert(std::abs(median - offset) < (similarity > 0.99 ? 0.5 : 10));
    out << "skipped " << clone->skipped << ", offset " << offset
        << " (median " << median << "), scale " << clone->scale
        << ", rotation " << clone->rotation * 180 / std::numbers::pi
        << ", correlation " << similarity
        << ", "
        << time.count() << "s\n";
    coords = clone->coords;
    original = copy;
  }
  return out.str();
}

void test_examples(const std::string &directory) {
  std::vector<std::future<std::string>> results;
  for (auto &e : examples)
    results.push_back(std::async(std::launch::async, test_example, std::cref(e),
                                 directory));
  for (auto &r : results)
    std::cout << r.get() << std::flush;
}

void test_not_found() {
  auto find = [](const fractals::view_coords &c, int power) {
    std::atomic<bool> stop = false;
    return fractals::find_shallow_clone(c, power, stop);
  };
  assert(!find({-0.5, 0.0, 2.0, 500}, 2));   // Initial view
  assert(!find({1.0, 1.0, 0.1, 500}, 2));    // Outside the set
  assert(!find({0.05, 0.05, 0.01, 500}, 2)); // Inside the set

  auto coords = get_coords(examples[0]);
  assert(!find(coords, 0)); // Unsupported fractals
  assert(!find(coords, 8));

  std::atomic<bool> stop = true;
  assert(!fractals::find_shallow_clone(coords, 2, stop));
}

class finished_listener : public fractals::view_listener {
public:
  std::atomic<int> finished = 0;
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void animation_finished(const fractals::calculation_metrics &) override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    if (m.fully_evaluated)
      ++finished;
  }
};

// Going to a clone doesn't change the maximum iterations
void test_iterations() {
  finished_listener listener;
  fractals::AnimatedRenderer renderer(listener);
  auto wait_after = [&](auto action) {
    const int before = listener.finished;
    action();
    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(60);
    while (listener.finished == before) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
  };

  renderer.resize(size, size);
  wait_after([&] { renderer.set_coords(get_coords(examples[0])); });
  const int iterations = renderer.iterations();

  for (int i = 0; i < 3; ++i) {
    std::atomic<bool> stop = false;
    auto clone =
        fractals::find_shallow_clone(renderer.view.get_coords(), 2, stop);
    assert(clone);
    wait_after([&] { renderer.set_coords(clone->coords); });
    std::cout << "Clone " << i + 1 << ": " << iterations
              << " iterations, otherwise " << renderer.iterations() << "\n";
    assert(renderer.iterations() != iterations);
    renderer.view.set_max_iterations(iterations);

    wait_after([&] { renderer.go_to_clone(clone->coords); });
    assert(renderer.iterations() == iterations);
    // Calculating the same view again
    wait_after([&] {
      renderer.resize(size, size);
      renderer.calculate_async();
    });
    assert(renderer.iterations() == iterations);
  }

  // They are adjusted again after moving
  wait_after([&] { renderer.zoom(2, size / 2, size / 2, false); });
  assert(renderer.iterations() != iterations);
}
} // namespace

int main(int argc, char **argv) {
  test_examples(argc > 1 ? argv[1] : "");
  test_not_found();
  test_iterations();
  return 0;
}
