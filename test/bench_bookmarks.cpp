// Measures how long it takes to calculate some bookmarks.
//
// Usage: bench_bookmarks bookmarks.json [size] [repeats] [filter]
//
// The bookmarks are those of mandelbrot-qt.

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
};

result calculate(const fractals::fractal &fractal,
                 const fractals::view_coords &coords, int size) {
  using clock = std::chrono::steady_clock;
  auto seconds = [](auto d) { return std::chrono::duration<double>(d).count(); };
  result r;
  std::atomic<bool> stop = false;
  auto factory = fractal.create();
  auto start = clock::now();
  auto calculation = factory->create(coords, size, size, stop);
  r.setup = seconds(clock::now() - start);
  std::atomic<int> next = 0;
  auto work = [&] {
    for (int i; (i = next++) < size * size;)
      calculation->calculate_slope(i % size, i / size);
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
    std::cerr << "Usage: bench_bookmarks bookmarks.json [size] [repeats] "
                 "[filter]\n";
    return 1;
  }
  std::ifstream file(argv[1]);
  const int size = argc > 2 ? std::atoi(argv[2]) : 200;
  const int repeats = argc > 3 ? std::atoi(argv[3]) : 3;
  const std::string filter = argc > 4 ? argv[4] : "";

  std::cout << "  total  setup  skipped\n";
  double total = 0, setup = 0;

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
    result best;
    for (int i = 0; i < repeats; ++i) {
      auto r = calculate(*fractal, coords, size);
      if (i == 0 || r.total < best.total)
        best = r;
    }

    total += best.total;
    setup += best.setup;
    std::cout << std::fixed << std::setprecision(3) << std::setw(7)
              << best.total << std::setw(7) << best.setup << std::setw(9)
              << std::setprecision(0) << best.skipped << "  " << b["Name"]
              << " (" << b["Radius"] << ", " << b["Iterations"] << ")"
              << std::endl;
  }
  std::cout << std::setprecision(2) << "Total " << total << "s, including "
            << setup << "s of setup\n";
}
