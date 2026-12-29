// Measures whether bilinear approximation is worthwhile.
//
// Usage: bench_bilinear bookmarks.json [size] [repeats] [filter]
//
// Calculates each bookmark with and without bilinear approximation, and compares
// the times and the images. The bookmarks are those of mandelbrot-qt.

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "registry.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {
using bookmark = std::map<std::string, std::string>;

// Just enough to read a list of objects containing strings and numbers
std::vector<bookmark> read_bookmarks(std::istream &is) {
  std::vector<bookmark> result;
  std::string key;
  bool have_key = false;
  auto value = [&](const std::string &s) {
    if (have_key)
      result.back()[key] = s;
    else
      key = s;
    have_key = !have_key;
  };
  for (char ch; is >> ch;) {
    if (ch == '{')
      result.emplace_back();
    else if (ch == '"') {
      std::string s;
      std::getline(is, s, '"');
      value(s);
    } else if (std::isdigit(ch) || ch == '-') {
      std::string s(1, ch);
      while (is && std::string("0123456789+-.eE").find(is.peek()) !=
                       std::string::npos)
        s += char(is.get());
      value(s);
    }
  }
  return result;
}

const fractals::fractal *find_fractal(const std::string &name) {
  for (auto *f :
       {&mandelbrot_fractal, &mandelbrot3_fractal, &mandelbrot4_fractal,
        &mandelbrot5_fractal, &mandelbrot6_fractal, &mandelbrot7_fractal})
    if (f->name() == name)
      return f;
  return nullptr;
}

struct result {
  double setup = 0, total = 0;
  double skipped = 0;
  std::vector<double> image;
};

result calculate(const fractals::fractal &fractal,
                 const fractals::view_coords &coords, int size, bool bilinear) {
  using clock = std::chrono::steady_clock;
  auto seconds = [](auto d) { return std::chrono::duration<double>(d).count(); };
  result r;
  r.image.resize(size * size);
  std::atomic<bool> stop = false;
  auto factory = fractal.create();
  factory->enable_bilinear(bilinear);
  auto start = clock::now();
  auto calculation = factory->create(coords, size, size, stop);
  r.setup = seconds(clock::now() - start);
  std::atomic<int> next = 0;
  auto work = [&] {
    for (int i; (i = next++) < size * size;)
      r.image[i] = calculation->calculate(i % size, i / size);
  };
  {
    std::vector<std::jthread> threads;
    for (unsigned i = 0; i < std::thread::hardware_concurrency(); ++i)
      threads.emplace_back(work);
  }
  r.total = seconds(clock::now() - start);
  r.skipped = calculation->average_skipped();
  return r;
}
} // namespace

int main(int argc, char **argv) {
  if (argc < 2) {
    std::cerr << "Usage: bench_bilinear bookmarks.json [size] [repeats] "
                 "[filter]\n";
    return 1;
  }
  std::ifstream file(argv[1]);
  const int size = argc > 2 ? std::atoi(argv[2]) : 200;
  const int repeats = argc > 3 ? std::atoi(argv[3]) : 3;
  const std::string filter = argc > 4 ? argv[4] : "";

  std::cout << "    off     on  speedup | setup off  on    | iterations skipped"
               " | differ  max    black\n";
  double total_off = 0, total_on = 0, log_speedup = 0;
  std::vector<double> speedups;

  for (auto &b : read_bookmarks(file)) {
    auto *fractal = find_fractal(b["Algorithm"]);
    if (!fractal || b["Name"].find(filter) == std::string::npos)
      continue;
    fractals::view_coords coords;
    std::stringstream(b["Re"]) >> coords.x;
    std::stringstream(b["Im"]) >> coords.y;
    std::stringstream(b["Radius"]) >> coords.r;
    coords.max_iterations = std::atoi(b["Iterations"].c_str());

    // Use the fastest, which has the least interference
    result best[2];
    for (int i = 0; i < repeats; ++i)
      for (int on = 0; on < 2; ++on) {
        auto r = calculate(*fractal, coords, size, on);
        if (i == 0 || r.total < best[on].total)
          best[on] = std::move(r);
      }

    int different = 0, black = 0;
    double max_difference = 0;
    for (int i = 0; i < size * size; ++i) {
      double x = best[0].image[i], y = best[1].image[i];
      if ((x == 0) != (y == 0))
        ++black;
      else if (std::abs(x - y) > 0.01) {
        ++different;
        max_difference = std::max(max_difference, std::abs(x - y));
      }
    }

    const double speedup = best[0].total / best[1].total;
    speedups.push_back(speedup);
    log_speedup += std::log(speedup);
    total_off += best[0].total;
    total_on += best[1].total;
    std::cout << std::fixed << std::setprecision(3) << std::setw(7)
              << best[0].total << std::setw(7) << best[1].total << std::setw(8)
              << std::setprecision(2) << speedup << "x |" << std::setprecision(3)
              << std::setw(7) << best[0].setup << std::setw(7) << best[1].setup
              << " | " << std::setprecision(0) << std::setw(8)
              << best[0].skipped << std::setw(8) << best[1].skipped << " | "
              << std::setw(6) << different << std::setw(7)
              << std::setprecision(1) << max_difference << std::setw(6) << black
              << "  " << b["Name"] << " (" << b["Radius"] << ", "
              << b["Iterations"] << ")" << std::endl;
  }
  if (speedups.empty())
    return 1;
  std::sort(speedups.begin(), speedups.end());
  std::cout << "\nTotal " << std::setprecision(2) << total_off << "s -> "
            << total_on << "s (" << total_off / total_on << "x)\nMean speedup "
            << std::exp(log_speedup / speedups.size()) << "x, median "
            << speedups[speedups.size() / 2] << "x, worst " << speedups.front()
            << "x, best " << speedups.back() << "x\n"
            << std::count_if(speedups.begin(), speedups.end(),
                             [](double s) { return s < 0.95; })
            << " of " << speedups.size() << " are slower by more than 5%\n";
}
