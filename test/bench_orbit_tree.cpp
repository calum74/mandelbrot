// Compares the speed and accuracy of the orbit tree with the usual calculation.
//
// Usage: bench_orbit_tree bookmarks.json [option=value]...
//
//   size=500        The width and height of the images
//   repeats=1       Use the fastest of this many attempts
//   filter=text     Only views whose name contains this
//   base=1          Whether to measure the usual calculation as well
//   tree=1          Whether to measure the tree
//   samples=0       How many pixels to compare with orbits at full precision
//   max_iterations  Skip views with more iterations than this
//   share=1         0 calculates every pixel separately, without using series
//   terms, tolerance (as a power of 2), min_pixels, max_pixels, batch_pixels,
//   min_direct_pixel (as a power of 2), threads
//                   See orbit_tree_options

#include "bookmarks.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"
#include "orbit_tree_fractal.hpp"
#include "../src/select_precision.hpp"

#include <chrono>
#include <iomanip>
#include <random>

namespace {
using image = std::vector<fractals::sloping_value>;

template <typename Fn> void parallel_for(int count, Fn fn) {
  std::atomic<int> next = 0;
  std::vector<std::jthread> threads;
  for (unsigned i = 0; i < std::thread::hardware_concurrency(); ++i)
    threads.emplace_back([&] {
      for (int i; (i = next++) < count;)
        fn(i);
    });
}

double calculate(const fractals::fractal &fractal,
                 const fractals::view_coords &coords, int size, int repeats,
                 image &pixels) {
  double best = INFINITY;
  pixels.resize(size * size);
  for (int i = 0; i < repeats; ++i) {
    std::atomic<bool> stop = false;
    auto factory = fractal.create();
    auto start = std::chrono::steady_clock::now();
    auto calculation = factory->create(coords, size, size, stop);
    parallel_for(size, [&](int y) {
      for (int x = 0; x < size; ++x)
        pixels[y * size + x] = calculation->calculate_slope(x, y);
    });
    best = std::min(best, std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - start)
                              .count());
  }
  return best;
}

// Without any approximations
double exact_depth(const fractals::view_coords &coords, int power, int size,
                   int x, int y) {
  return fractals::select_precision(coords, power, [&]<int N, int Precision>() {
    using Real = numbers::high_precision_real<Precision>;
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
        return 0.0;
    }
  });
}

bool differs(double a, double b) { return !(std::abs(a - b) <= 0.01); }

bool slope_differs(const fractals::sloping_value &a,
                   const fractals::sloping_value &b) {
  return !(std::hypot(a.dx - b.dx, a.dy - b.dy) <=
           0.01 * (1 + std::hypot(a.dx, a.dy)));
}
} // namespace

int main(int argc, char **argv) {
  std::map<std::string, std::string> args;
  for (int i = 2; i < argc; ++i) {
    std::string arg = argv[i];
    auto equals = arg.find('=');
    if (equals == std::string::npos)
      argc = 0;
    else
      args[arg.substr(0, equals)] = arg.substr(equals + 1);
  }
  if (argc < 2) {
    std::cerr << "Usage: bench_orbit_tree bookmarks.json [option=value]...\n";
    return 1;
  }
  auto get = [&](const char *name, int value) {
    return args.contains(name) ? std::stoi(args[name]) : value;
  };
  const int size = get("size", 500), repeats = get("repeats", 1),
            samples = get("samples", 0);
  const bool base = get("base", 1), tree = get("tree", 1);
  auto &settings = fractals::get_orbit_tree_settings();
  auto &options = settings.options;
  settings.terms = get("terms", settings.terms);
  if (args.contains("tolerance"))
    options.tolerance = std::exp2(get("tolerance", 0));
  options.share_iterations = get("share", options.share_iterations);
  options.min_pixels = get("min_pixels", options.min_pixels);
  options.max_pixels = get("max_pixels", options.max_pixels);
  options.batch_pixels = get("batch_pixels", options.batch_pixels);
  if (args.contains("min_direct_pixel"))
    options.min_direct_pixel = std::exp2(get("min_direct_pixel", 0));
  options.threads = get("threads", options.threads);

  std::ifstream file(argv[1]);
  double total_base = 0, total_tree = 0, log_ratio = 0, log_tree = 0;
  long wrong_base = 0, wrong_tree = 0, checked = 0, compared = 0, different = 0,
       slopes = 0;
  int views = 0, faster = 0;
  std::cout << "   base   tree  ratio  shared%  tiles/px  steps/px  skips/px  "
               "rebases differ%"
            << (samples ? "  wrong: base tree" : "") << "\n"
            << std::fixed;

  for (auto &b : read_bookmarks(file)) {
    const auto *fractal = find_fractal(b["Algorithm"]);
    if (!fractal ||
        b["Name"].find(args["filter"]) == std::string::npos)
      continue;
    const int power = fractal->create()->power();
    const auto coords = get_coords(b);
    const auto *tree_fractal = fractals::orbit_tree_fractal(power);
    if (!tree_fractal ||
        coords.max_iterations > get("max_iterations", 1 << 30))
      continue;

    image image1, image2;
    const double t1 =
        base ? calculate(*fractal, coords, size, repeats, image1) : 0;
    const double t2 =
        tree ? calculate(*tree_fractal, coords, size, repeats, image2) : 0;
    ++views;
    total_base += t1;
    total_tree += t2;
    log_tree += std::log(t2);
    const auto &s = settings.statistics;
    const double pixels = double(size) * size;
    long n = 0;
    if (base && tree) {
      log_ratio += std::log(t1 / t2);
      faster += t2 < t1;
      for (int i = 0; i < size * size; ++i) {
        const bool d = differs(image1[i].value, image2[i].value);
        n += d;
        slopes += !d && slope_differs(image1[i], image2[i]);
      }
      different += n;
      compared += size * size;
    }
    std::cout << std::setprecision(3) << std::setw(7) << t1 << std::setw(7)
              << t2 << std::setprecision(2) << std::setw(7) << t1 / t2
              << std::setw(9) << std::setprecision(1)
              << 100.0 * s.shared_iterations / std::max(1L, s.total_iterations)
              << std::setprecision(3) << std::setw(10) << s.tiles / pixels
              << std::setprecision(1) << std::setw(10) << s.tile_steps / pixels
              << std::setw(10) << s.tile_skips / pixels << std::setw(9)
              << s.tile_rebases << std::setprecision(2) << std::setw(8)
              << 100 * n / pixels;

    if (samples) {
      // Always choose the same pixels
      std::minstd_rand random(1);
      std::vector<int> chosen(samples);
      for (auto &i : chosen)
        i = random() % (size * size);
      std::atomic<int> w1 = 0, w2 = 0;
      parallel_for(samples, [&](int k) {
        const int i = chosen[k];
        const double e = exact_depth(coords, power, size, i % size, i / size);
        w1 += base && differs(image1[i].value, e);
        w2 += tree && differs(image2[i].value, e);
      });
      wrong_base += w1;
      wrong_tree += w2;
      checked += samples;
      std::cout << std::setw(12) << w1 << std::setw(5) << w2;
    }
    std::cout << "  " << b["Name"] << " (" << b["Radius"] << ", "
              << b["Iterations"] << ")" << std::endl;
  }
  std::cout << std::setprecision(2) << views << " views: " << total_base
            << "s, tree " << total_tree << "s (geometric mean "
            << 1000 * std::exp(log_tree / views) << "ms)";
  if (compared)
    std::cout << ", total ratio " << total_base / total_tree
              << ", geometric mean ratio " << std::exp(log_ratio / views)
              << ", faster in " << faster << ", "
              << std::setprecision(3) << 100.0 * different / compared
              << "% different, another " << 100.0 * slopes / compared
              << "% have different slopes";
  if (checked)
    std::cout << std::setprecision(2) << ", wrong "
              << 100.0 * wrong_base / checked << "% and tree "
              << 100.0 * wrong_tree / checked << "%";
  std::cout << "\n";
}
