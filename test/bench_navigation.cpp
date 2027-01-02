// Measures where AnimatedRenderer::auto_navigate() goes, and how smoothly.
//
// Usage: bench_navigation bookmarks.json [seconds] [width] [height] [step]
//                         [filter] [quality|fixed] [seed]
//
// This starts from some well-known shallow places, and from the bookmarks of mandelbrot-qt whose
// names contain `filter`. `step` is the time in seconds passed to
// set_animation_speed(). The views are calculated again afterwards to see what was
// really there, so this takes a little longer than `seconds` for each.

#include "animated_renderer.hpp"
#include "bookmarks.hpp"
#include "calculation_metrics.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

using namespace std::literals::chrono_literals;

namespace {
using clock_type = std::chrono::steady_clock;

double seconds(clock_type::duration d) {
  return std::chrono::duration<double>(d).count();
}

struct step {
  fractals::view_coords coords;
  bool finished = false;
  double render_time = 0;
};

class listener : public fractals::view_listener {
public:
  fractals::AnimatedRenderer *renderer = nullptr;
  std::mutex mutex;
  std::vector<step> steps;

  void calculation_started(numbers::radius, int) override {
    std::lock_guard<std::mutex> lock(mutex);
    steps.push_back({renderer->view.get_coords()});
  }
  void calculation_finished(const fractals::calculation_metrics &m) override {
    std::lock_guard<std::mutex> lock(mutex);
    steps.back().finished = m.fully_evaluated;
    steps.back().render_time = m.render_time_seconds;
  }
  void values_changed() override {}
  void animation_finished(const fractals::calculation_metrics &) override {}
};

// What is really in a view, as proportions of the image
struct contents {
  double solid = 0, noisy = 0, boundary = 0;
  bool minibrot = false; // There is a whole one in the middle
};

contents examine(const fractals::fractal &fractal, fractals::view_coords coords,
                 double full_height) {
  constexpr int w = 100, h = 80;
  std::atomic<bool> stop = false;
  auto calculation = fractal.create()->create(coords, w, h, stop);
  std::atomic<int> next = 0, solid = 0, noisy = 0, boundary = 0,
                   solid_edge = 0;
  std::atomic<bool> solid_center = false;
  auto work = [&] {
    for (int i; (i = next++) < w * h;) {
      const auto p = calculation->calculate_slope(i % w, i / w);
      // The slope at the original resolution
      const double slope = std::hypot(p.dx, p.dy) * h / full_height;
      solid += p.value == 0;
      if (p.value == 0) {
        const int x = i % w, y = i / w;
        solid_edge += x == 0 || y == 0 || x == w - 1 || y == h - 1;
        if (x == w / 2 && y == h / 2)
          solid_center = true;
      }
      noisy += slope > 3;
      boundary += p.value == 0 || slope * full_height / h > 1;
    }
  };
  {
    std::vector<std::jthread> threads;
    for (unsigned i = 0; i < std::thread::hardware_concurrency(); ++i)
      threads.emplace_back(work);
  }
  constexpr double n = w * h;
  return {solid / n, noisy / n, boundary / n,
          solid_center && solid_edge == 0 && solid > 0.03 * n};
}

double percentile(std::vector<double> v, double p) {
  if (v.empty())
    return 0;
  std::sort(v.begin(), v.end());
  return v[std::min(v.size() - 1, std::size_t(p * v.size()))];
}

void run(const std::string &name, const fractals::fractal &fractal,
         const fractals::view_coords *start, double duration, int w, int h,
         double step_duration, bool quality, unsigned seed) {
  listener l;
  fractals::AnimatedRenderer renderer(l);
  l.renderer = &renderer;
  renderer.set_threading(0);
  renderer.view.set_navigation_seed(seed);
  renderer.set_animation_speed(std::chrono::duration<double>(step_duration),
                               !quality);
  renderer.resize(w, h);
  renderer.view.set_fractal(fractal, true, false);
  renderer.set_coords(start ? *start : renderer.initial_coords());
  auto first_finished = [&] {
    std::lock_guard<std::mutex> lock(l.mutex);
    return !l.steps.empty() && l.steps.back().finished;
  };
  while (!first_finished())
    std::this_thread::sleep_for(1ms);
  std::this_thread::sleep_for(20ms); // Until the rest of the library knows

  // Measure the speed in zooms of x2 per second
  std::vector<double> speeds;
  renderer.auto_navigate();
  const auto begin = clock_type::now();
  auto last_time = begin;
  double last_r = renderer.get_progress().radius.ln_r();
  const double first_r = last_r;
  while (seconds(clock_type::now() - begin) < duration &&
         renderer.get_progress().animating) {
    std::this_thread::sleep_for(50ms);
    const double r = renderer.get_progress().radius.ln_r();
    const auto now = clock_type::now();
    speeds.push_back((last_r - r) / std::log(2.0) / seconds(now - last_time));
    last_r = r;
    last_time = now;
  }
  const double elapsed = seconds(last_time - begin);
  const bool stopped = !renderer.get_progress().animating;
  renderer.cancel_animations();
  renderer.view.set_coords(fractals::view_coords{renderer.view.get_coords()},
                           false);

  std::vector<step> steps;
  {
    std::lock_guard<std::mutex> lock(l.mutex);
    steps = l.steps;
  }
  if (!stopped)
    steps.pop_back(); // Started by cancel_animations()

  int iterations = 0, unfinished = 0, lost_void = 0, lost_solid = 0,
      minibrots = 0;
  bool was_minibrot = true; // Ignore one that we start from
  for (auto &s : steps)
    iterations = std::max(iterations, s.coords.max_iterations);
  std::vector<double> times, turns, noise;
  double fx = 0, fy = 0;
  for (std::size_t i = 1; i < steps.size(); ++i) {
    auto &s = steps[i];
    unfinished += !s.finished;
    times.push_back(s.render_time);
    auto coords = s.coords;
    coords.max_iterations = iterations;
    const auto c = examine(fractal, coords, h);
    noise.push_back(c.noisy);
    lost_void += c.boundary < 0.001;
    lost_solid += c.solid > 0.9;
    minibrots += c.minibrot && !was_minibrot;
    was_minibrot = c.minibrot;

    // The fixed point of this zoom
    const auto p = steps[i - 1].coords.map_point(w, h, s.coords);
    const double x = 2 * p.x - w / 2.0, y = 2 * p.y - h / 2.0;
    if (i > 1)
      turns.push_back(std::hypot(x - fx, y - fy) / h);
    fx = x;
    fy = y;
  }

  const int n = int(steps.size()) - 1;
  std::cout << std::fixed << std::setprecision(2) << std::left << std::setw(26)
            << name.substr(name.rfind('/') + 1).substr(0, 25) << std::right
            << std::setw(5) << n << std::setw(6) << unfinished << std::setw(6)
            << lost_void << std::setw(6) << lost_solid << std::setw(6)
            << minibrots << std::setw(8)
            << percentile(noise, 0.5) << std::setw(8) << percentile(times, 0.5)
            << std::setw(8) << percentile(times, 1) << std::setw(8)
            << (first_r - last_r) / std::log(2.0) / elapsed << std::setw(8)
            << percentile(speeds, 0.05) << std::setw(8)
            << percentile(speeds, 0.95) << std::setw(8)
            << percentile(turns, 0.5) << std::setw(8) << percentile(turns, 1)
            << std::setw(9) << iterations << (stopped ? " stopped" : "")
            << std::endl;
}
} // namespace

int main(int argc, char **argv) {
  if (argc < 2) {
    std::cerr << "Usage: bench_navigation bookmarks.json [seconds] [width] "
                 "[height] [step] [filter] [quality|fixed] [seed]\n";
    return 1;
  }
  std::ifstream file(argv[1]);
  const double duration = argc > 2 ? std::atof(argv[2]) : 10;
  const int w = argc > 3 ? std::atoi(argv[3]) : 800;
  const int h = argc > 4 ? std::atoi(argv[4]) : 640;
  const double step_duration = argc > 5 ? std::atof(argv[5]) : 0.75;
  const std::string filter = argc > 6 ? argv[6] : "Randoms";
  const bool quality = argc > 7 && std::string(argv[7]) == "quality";
  const unsigned seed = argc > 8 ? std::atoi(argv[8]) : 1;

  // Steps, those that weren't finished, those that are empty or solid, how many
  // times it arrived at a minibrot, the median
  // proportion of noisy pixels, the median and maximum time to calculate an image,
  // the speed (mean, 5% and 95%) in zooms per second, and how far the fixed point
  // moves between steps (median and maximum) relative to the height
  std::cout << "                          steps unfin  void solid minis   noisy    time"
               "     max   speed      5%     95%    turn     max  max iter\n";
  run("Initial", mandelbrot_fractal, nullptr, duration, w, h, step_duration,
      quality, seed);
  const std::pair<const char *, fractals::view_coords> places[] = {
      {"Seahorse valley", {-0.75, 0.1, 0.05, 1000}},
      {"Elephant valley", {0.28, 0.01, 0.02, 1000}},
      {"Antenna", {-1.75, 0.0, 0.05, 1000}}};
  for (auto &[name, coords] : places)
    run(name, mandelbrot_fractal, &coords, duration, w, h, step_duration,
        quality, seed);
  for (auto &b : read_bookmarks(file)) {
    auto *fractal = find_fractal(b["Algorithm"]);
    if (!fractal || b["Name"].find(filter) == std::string::npos)
      continue;
    const auto coords = get_coords(b);
    run(b["Name"], *fractal, &coords, duration, w, h, step_duration, quality,
        seed);
  }
}
