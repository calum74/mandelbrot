/*
  The orbit tree: calculates a whole image by dividing it into tiles, where each
  tile has a Taylor series that gives the orbits of all of its points. See
  doc/orbit_tree.md.

  Each tile consists of the orbit of its center, and the series

    P(u) = a_1.u + a_2.u^2 + ... + a_K.u^K

  where u is the position in the tile, scaled so that |u| <= 1, and P(u) is the
  distance between the orbits of u and of the center. When P becomes inaccurate,
  the tile is split, and the series is translated to the centers of its children.
  Very small tiles are split into pixels, which are iterated as usual.

  Only the current iteration of each tile is needed, so nothing is stored except
  for the reference orbit. All iterations are exact except for rounding,
  truncating the series, and the steps of the bilinear_table.
*/

#pragma once

#include "flush_denormals.hpp"
#include "fractal_calculation.hpp"
#include "orbit.hpp"
#include "pixel_batch.hpp"
#include "plane.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <complex>
#include <condition_variable>
#include <mutex>
#include <span>
#include <thread>
#include <vector>

namespace mandelbrot {

// The terms a_1 ... a_K of a series without a constant term. T is a real number.
template <typename T, int K> struct tile_series {
  static_assert(K >= 4 && K % 4 == 0);

  // Separate arrays are easier for the compiler to vectorize
  std::array<T, K> re{}, im{};

  std::complex<T> operator[](int i) const { return {re[i], im[i]}; }

  void set(int i, const std::complex<T> &x) {
    re[i] = numbers::normalize(x.real());
    im[i] = numbers::normalize(x.imag());
  }

  static T magnitude(const T &x) {
    if constexpr (std::same_as<T, double>)
      return std::abs(x);
    else
      return x.mantissa() < 0 ? T(-x) : x;
  }

  // An upper bound on |P(u)|, where |u| <= 1
  T bound() const {
    if constexpr (std::same_as<T, double>) {
      double sum[4] = {};
      for (int i = 0; i < K; i += 4)
        for (int j = 0; j < 4; ++j)
          sum[j] += std::abs(re[i + j]) + std::abs(im[i + j]);
      return sum[0] + sum[1] + sum[2] + sum[3];
    } else {
      T sum{};
      for (int i = 0; i < K; ++i)
        sum = sum + magnitude(re[i]) + magnitude(im[i]);
      return numbers::normalize(sum);
    }
  }

  // The size of the last terms, which indicates the size of the missing ones.
  // Uses two terms because one of them could be 0 by symmetry.
  T tail() const {
    return magnitude(re[K - 1]) + magnitude(im[K - 1]) + magnitude(re[K - 2]) +
           magnitude(im[K - 2]);
  }

  // Finds P(u) and P'(u)
  std::pair<std::complex<T>, std::complex<T>>
  evaluate(const std::complex<double> &u) const {
    const std::complex<T> x{T(u.real()), T(u.imag())};
    std::complex<T> p = (*this)[K - 1], d{};
    for (int i = K - 2; i >= -1; --i) {
      d = numbers::normalize(multiply(d, x) + p);
      p = multiply(p, x);
      if (i >= 0)
        p = p + (*this)[i];
      p = numbers::normalize(p);
    }
    return {p, d};
  }

  // Finds P(shift + scale.u) - P(shift), using Horner's method. This is
  // Theorem 1 of doc/orbit_tree.md for any number of terms.
  tile_series translate(const std::complex<double> &shift, double scale) const {
    tile_series result = *this;
    const T x(shift.real()), y(shift.imag());
    // Start with the constant term, even though it isn't stored
    for (int i = -1; i < K; ++i)
      for (int j = K - 2; j >= std::max(i, 0); --j) {
        const T re1 = result.re[j + 1], im1 = result.im[j + 1];
        result.re[j] = numbers::normalize(result.re[j] + (re1 * x - im1 * y));
        result.im[j] = numbers::normalize(result.im[j] + (re1 * y + im1 * x));
      }
    double power = scale;
    for (int i = 0; i < K; ++i, power *= scale) {
      result.re[i] = numbers::normalize(result.re[i] * T(power));
      result.im[i] = numbers::normalize(result.im[i] * T(power));
    }
    return result;
  }

  // Multiplies by a constant
  tile_series scale(const std::complex<T> &x) const {
    tile_series result;
    const T xr = x.real(), xi = x.imag();
    for (int i = 0; i < K; ++i) {
      result.re[i] = numbers::normalize(re[i] * xr - im[i] * xi);
      result.im[i] = numbers::normalize(re[i] * xi + im[i] * xr);
    }
    return result;
  }

  // Adds P^2
  void add_square(const tile_series &p) {
    for (int i = 0; 2 * i + 1 < K; ++i) {
      const T xr = p.re[i], xi = p.im[i];
      re[2 * i + 1] = numbers::normalize(re[2 * i + 1] + (xr * xr - xi * xi));
      im[2 * i + 1] = numbers::normalize(im[2 * i + 1] + T(2) * xr * xi);
      add_product(p, T(2) * xr, T(2) * xi, i, i + 1);
    }
  }

  // Adds P.Q
  void add_product(const tile_series &p, const tile_series &q) {
    for (int i = 0; i + 1 < K; ++i)
      add_product(q, p.re[i], p.im[i], i, 0);
  }

  // Finds (z+P)^N - z^N, truncated to K terms
  template <int N> tile_series step(const std::complex<T> &z) const {
    if constexpr (N == 2) {
      auto result = scale({T(2) * z.real(), T(2) * z.imag()});
      result.add_square(*this);
      return result;
    } else {
      return power<N>(z).second;
    }
  }

  template <typename U> tile_series<U, K> cast() const {
    tile_series<U, K> result;
    for (int i = 0; i < K; ++i) {
      result.re[i] = numbers::normalize(numbers::number_cast<U>(re[i]));
      result.im[i] = numbers::normalize(numbers::number_cast<U>(im[i]));
    }
    return result;
  }

private:
  // Finds (z+P)^N as a constant and a series. Uses repeated squaring, because a
  // square costs half as much as a product.
  template <int N>
  std::pair<std::complex<T>, tile_series>
  power(const std::complex<T> &z) const {
    if constexpr (N == 1)
      return {z, *this};
    else if constexpr (N % 2 == 0) {
      const auto [x, p] = power<N / 2>(z);
      return {numbers::normalize(multiply(x, x)), p.template step<2>(x)};
    } else {
      const auto [x, p] = power<N - 1>(z);
      auto result = p.scale(z);
      const auto other = scale(x);
      for (int i = 0; i < K; ++i) {
        result.re[i] = numbers::normalize(result.re[i] + other.re[i]);
        result.im[i] = numbers::normalize(result.im[i] + other.im[i]);
      }
      result.add_product(p, *this);
      return {numbers::normalize(multiply(x, z)), result};
    }
  }

  static std::complex<T> multiply(const std::complex<T> &a,
                                  const std::complex<T> &b) {
    return numbers::mul(a, b);
  }

  // Adds x.u^(i+1).P, starting from term j of P
  void add_product(const tile_series &p, T xr, T xi, int i, int j) {
    T *const r = re.data() + i + 1, *const m = im.data() + i + 1;
    for (; j < K - 1 - i; ++j) {
      r[j] = numbers::normalize(r[j] + (xr * p.re[j] - xi * p.im[j]));
      m[j] = numbers::normalize(m[j] + (xr * p.im[j] + xi * p.re[j]));
    }
  }
};

struct orbit_tree_options {
  // If this is false, then every pixel is calculated separately from its first
  // iteration, and tiles only divide up the work. Everything else is the same, so
  // this measures how much is saved by sharing iterations.
  bool share_iterations = true;

  // The largest size of the last terms, relative to the whole series
  double tolerance = 0x1p-40;

  // Tiles with at most this many pixels are split into pixels
  int min_pixels = 64;

  // Tiles with more pixels than this are always split before the pixels are
  // calculated, to share the work between threads.
  int max_pixels = 1024;

  // Collect this many pixels before calculating them using SIMD. 0 means to
  // calculate them one at a time.
  int batch_pixels = 512;

  // If pixels are at least this far apart, then don't use perturbation in
  // batches, see pixel_batch. This is still faster for smaller pixels, but would
  // be less accurate. In these views, the reference orbit uses a double anyway,
  // so nothing is lost.
  double min_direct_pixel = 0x1p-33;

  // 0 means to use all of the cores
  int threads = 0;
};

struct orbit_tree_statistics {
  long tiles = 0;            // Including those that were split
  long tile_steps = 0;       // Iterations of a series
  long tile_skips = 0;       // Steps from the bilinear_table
  long tile_rebases = 0;     // How often a tile went back to the start of the
                             // reference orbit
  long interior_pixels = 0;  // Pixels in tiles that never escape
  long pixels = 0;           // Pixels that needed to be calculated separately
  long total_iterations = 0;  // The iterations of the pixels that escaped
  long shared_iterations = 0; // How many of those were calculated by a tile

  void operator+=(const orbit_tree_statistics &s) {
    tiles += s.tiles;
    tile_steps += s.tile_steps;
    tile_skips += s.tile_skips;
    tile_rebases += s.tile_rebases;
    interior_pixels += s.interior_pixels;
    pixels += s.pixels;
    shared_iterations += s.shared_iterations;
    total_iterations += s.total_iterations;
  }
};

/*
  Calculates an image using a tree of orbits.

  C is the type of the orbit, which must be std::complex<double>. DeltaType can
  have an extended exponent. K is the number of terms in each series.
  ReferenceOrbit is a bilinear_orbit_values.
*/
template <complex C, complex DeltaType, int K, typename ReferenceOrbit>
class orbit_tree {
  static_assert(std::same_as<C, std::complex<double>>);

public:
  using delta_real = typename DeltaType::value_type;
  static constexpr int power = ReferenceOrbit::calculation::order;

  // `plane` maps pixels to deltas. `offset` is the position of the pixel
  // (ref_x, ref_y) relative to the reference orbit.
  template <typename Real>
  orbit_tree(const ReferenceOrbit &reference,
             const fractals::plane<Real, delta_real> &plane, double ref_x,
             double ref_y, const DeltaType &offset, int max_iterations,
             const orbit_tree_options &options = {})
      : reference{reference}, table{reference.get_bilinear_table()},
        width{plane.pw}, height{plane.ph}, pixel_size{plane.dx}, ref_x{ref_x},
        ref_y{ref_y}, offset{offset}, max_iterations{max_iterations}, options{options} {
    const double cos = numbers::number_cast<double>(plane.cos),
                 sin = numbers::number_cast<double>(plane.sin);
    // Stops at the first value that isn't real, which is usually immediately
    real_reference =
        std::all_of(reference.data(), reference.data() + reference.size(),
                    [](const C &z) { return z.imag() == 0; });
    pixel_offset = {numbers::number_cast<double>(offset.real() / pixel_size),
                    numbers::number_cast<double>(offset.imag() / pixel_size)};
    column = {cos, sin};
    row = numbers::number_cast<double>(plane.dy / plane.dx) *
          std::complex<double>{-sin, cos};
  }

  // Calculates the depth and slope of each pixel. `needed` and `fn` are the same
  // as fractal_calculation::calculate_tiles(). `max_norm` is the bailout value.
  template <typename Fn>
  orbit_tree_statistics calculate(double max_norm, std::span<const char> needed,
                                  const std::atomic<bool> &stop,
                                  const Fn &fn) const {
    const auto area = trim({0, 0, width, height}, needed);
    if (area.pixels() == 0)
      return {};
    int threads = options.threads;
    if (threads <= 0)
      threads = std::max(1u, std::thread::hardware_concurrency());
    scheduler work(threads, make_root(area));
    std::vector<orbit_tree_statistics> statistics(threads);
    auto run = [&](int i) {
      const flush_denormals flush;
      // Not shared, to avoid contention
      orbit_tree_statistics s;
      worker<Fn>{*this, max_norm, needed, stop, fn, work, s}.run();
      statistics[i] = s;
    };
    {
      std::vector<std::jthread> pool;
      for (int i = 1; i < threads; ++i)
        pool.emplace_back(run, i);
      run(0);
    }
    for (int i = 1; i < threads; ++i)
      statistics[0] += statistics[i];
    return statistics[0];
  }

private:
  // The pixels [x0,x1) x [y0,y1)
  struct rectangle {
    int x0, y0, x1, y1;
    int width() const { return x1 - x0; }
    int height() const { return y1 - y0; }
    long pixels() const { return long(width()) * height(); }
    std::complex<double> center() const {
      return {0.5 * (x0 + x1 - 1), 0.5 * (y0 + y1 - 1)};
    }
  };

  // The state of a tile at one iteration
  template <typename T> struct state {
    int n, j; // The iteration, and the iteration of the reference orbit
    std::complex<T> epsilon; // The center, relative to the reference orbit
    tile_series<T, K> series;
  };

  struct tile {
    rectangle area;
    DeltaType delta; // The center, relative to the reference orbit
    double radius;   // In pixels
    state<delta_real> current;
  };

  static constexpr bool extended = !std::same_as<DeltaType, C>;

  // The range where a double can be used, given the bound of a series. The gap
  // avoids switching back and forth.
  static constexpr double min_large = 0x1p-800, min_double = 0x1p-850;

  static bool is_large(const auto &bound) {
    return numbers::number_cast<double>(bound) > min_large;
  }

  const ReferenceOrbit &reference;
  const bilinear_table &table;
  int width, height;
  delta_real pixel_size;
  double ref_x, ref_y;
  DeltaType offset;
  std::complex<double> pixel_offset; // The same, in pixels
  std::complex<double> column, row; // The direction of the pixels
  int max_iterations;
  orbit_tree_options options;
  bool real_reference; // Whether the reference orbit is on the real axis

  // The distance of a point from the reference, given a distance in pixels
  std::complex<double> direction(const std::complex<double> &pixels) const {
    return pixels.real() * column + pixels.imag() * row;
  }

  DeltaType get_delta(const std::complex<double> &position) const {
    auto d = direction(position - std::complex<double>{ref_x, ref_y});
    return numbers::normalize(DeltaType{delta_real(d.real()) * pixel_size,
                                        delta_real(d.imag()) * pixel_size} +
                              offset);
  }

  // The distance from the center to the center of the furthest pixel
  double get_radius(const rectangle &area) const {
    // Not 0 for a single pixel
    return std::hypot(std::max(0.5, 0.5 * (area.width() - 1)),
                      std::max(0.5, 0.5 * (area.height() - 1)) * std::abs(row));
  }

  // Removes any edges that aren't needed. The result can be empty.
  rectangle trim(rectangle r, std::span<const char> needed) const {
    auto empty = [&](int x0, int y0, int x1, int y1) {
      for (int y = y0; y < y1; ++y)
        for (int x = x0; x < x1; ++x)
          if (needed[std::size_t(y) * width + x])
            return false;
      return true;
    };
    while (r.y0 < r.y1 && empty(r.x0, r.y0, r.x1, r.y0 + 1))
      ++r.y0;
    while (r.y0 < r.y1 && empty(r.x0, r.y1 - 1, r.x1, r.y1))
      --r.y1;
    if (r.y0 == r.y1)
      return {};
    while (empty(r.x0, r.y0, r.x0 + 1, r.y1))
      ++r.x0;
    while (empty(r.x1 - 1, r.y0, r.x1, r.y1))
      --r.x1;
    return r;
  }

  // The depth and slope of a pixel. These are the same formulae as
  // mandelbrot.cpp.
  fractals::sloping_value get_value(const C &z, int iteration,
                                    const C &derivative) const {
    const double log2_norm = std::log2(numbers::norm(z));
    const double log_z = 0.5 * log2_norm * std::log(2.0);
    fractals::sloping_value result{
        iteration + 1 - std::log2(log2_norm) / std::log2(double(power)), 0,
        0};
    const auto w = derivative / z;
    const double scale = -1.0 / (log_z * std::log(double(power)));
    const float dx = float(scale * (w * column).real()),
                dy = float(scale * (w * row).real());
    if (std::isfinite(dx) && std::isfinite(dy)) {
      result.dx = dx;
      result.dy = dy;
    }
    return result;
  }

  tile make_root(const rectangle &area) const {
    tile root;
    root.area = area;
    root.delta = get_delta(root.area.center());
    root.radius = get_radius(root.area);
    root.current = {0, 0, {}, {}};
    return root;
  }

  tile make_child(const tile &parent, const rectangle &area) const {
    tile child;
    child.area = area;
    child.delta = get_delta(area.center());
    child.radius = get_radius(area);
    const auto shift =
        direction(area.center() - parent.area.center()) / parent.radius;
    child.current.n = parent.current.n;
    child.current.j = parent.current.j;
    // Theorem 2
    auto translate = [&](const auto &series) {
      child.current.epsilon = numbers::normalize(
          parent.current.epsilon +
          numbers::number_cast<DeltaType>(series.evaluate(shift).first));
      child.current.series =
          series.translate(shift, child.radius / parent.radius)
              .template cast<delta_real>();
    };
    const auto &series = parent.current.series;
    if constexpr (extended) {
      // This is much faster
      if (is_large(series.bound())) {
        translate(series.template cast<double>());
        return child;
      }
    }
    translate(series);
    return child;
  }

  // Tiles that are waiting to be calculated
  class scheduler {
  public:
    scheduler(int threads, tile root) : busy{threads}, tiles{std::move(root)} {}

    // Whether another thread has nothing to do
    bool is_hungry() const { return hungry.load(std::memory_order_relaxed) > 0; }

    void push(tile t) {
      {
        std::lock_guard<std::mutex> lock(mutex);
        tiles.push_back(std::move(t));
        --hungry;
      }
      condition.notify_one();
    }

    // Waits for another tile. Returns false if everything has finished.
    bool pop(tile &t) {
      std::unique_lock<std::mutex> lock(mutex);
      --busy;
      ++hungry;
      if (busy == 0 && tiles.empty())
        condition.notify_all();
      condition.wait(lock, [&] { return !tiles.empty() || busy == 0; });
      if (tiles.empty())
        return false;
      t = std::move(tiles.back());
      tiles.pop_back();
      ++busy;
      return true;
    }

  private:
    std::mutex mutex;
    std::condition_variable condition;
    int busy;
    std::vector<tile> tiles;

    // The number of waiting threads, less the number of tiles for them. The
    // first tile is taken without being pushed.
    std::atomic<int> hungry = -1;
  };

  template <typename Fn> struct worker {
    const orbit_tree &tree;
    const double max_norm;
    const std::span<const char> needed;
    const std::atomic<bool> &stop;
    const Fn &fn;
    scheduler &work;
    orbit_tree_statistics &statistics;
    std::vector<tile> stack = {};
    std::vector<fractals::calculated_point> points = {};
    std::vector<batch_pixel> batch = {}; // Pixels waiting to be calculated
    std::vector<batch_pixel> current_batch = {};
    std::vector<batch_pixel> unfinished = {}; // These need more precision

    enum class result { split, pixels, interior, change_type };

    void run() {
      tile t;
      while (work.pop(t)) {
        stack.push_back(std::move(t));
        while (!stack.empty()) {
          if (stop) {
            stack.clear();
            break;
          }
          if (stack.size() > 1 && work.is_hungry()) {
            // The first one is the largest
            work.push(std::move(stack.front()));
            stack.erase(stack.begin());
          }
          t = std::move(stack.back());
          stack.pop_back();
          calculate(t);
          // This can add pixels to the next batch
          while (!batch.empty() &&
                 (stack.empty() ||
                  batch.size() >= std::size_t(tree.options.batch_pixels)))
            calculate_batch();
        }
      }
    }

    void calculate(tile &t) {
      ++statistics.tiles;
      const auto pixels = t.area.pixels();
      if (!tree.options.share_iterations) {
        if (pixels > tree.options.min_pixels)
          split(t);
        else
          calculate_pixels(t);
        return;
      }
      switch (iterate(t)) {
      case result::interior:
        if (stop)
          return; // It could have been interrupted
        statistics.interior_pixels += pixels;
        for_each_pixel(t, [&](int x, int y) {
          points.push_back({x, y, {0, 0, 0}});
        });
        break;
      case result::split:
        if (pixels > tree.options.min_pixels) {
          split(t);
          break;
        }
        [[fallthrough]];
      default:
        if (pixels > tree.options.max_pixels)
          split(t);
        else
          calculate_pixels(t);
      }
    }

    void split(const tile &t) {
      const auto &a = t.area;
      const int mx = (a.x0 + a.x1) / 2, my = (a.y0 + a.y1) / 2;
      // Avoid thin tiles
      const bool split_x = 2 * a.width() > a.height();
      const bool split_y = 2 * a.height() > a.width();
      auto push = [&](const rectangle &r) {
        if (auto area = tree.trim(r, needed); area.pixels() > 0)
          stack.push_back(tree.make_child(t, area));
      };
      if (split_x && split_y) {
        push({a.x0, a.y0, mx, my});
        push({mx, a.y0, a.x1, my});
        push({a.x0, my, mx, a.y1});
        push({mx, my, a.x1, a.y1});
      } else if (split_x) {
        push({a.x0, a.y0, mx, a.y1});
        push({mx, a.y0, a.x1, a.y1});
      } else {
        push({a.x0, a.y0, a.x1, my});
        push({a.x0, my, a.x1, a.y1});
      }
    }

    // Iterates a tile for as long as its series is accurate
    result iterate(tile &t) {
      const double delta_radius =
          t.radius * numbers::number_cast<double>(tree.pixel_size);
      interior_detector<power> detector(t.current.n, tree.max_iterations,
                                        delta_radius);
      if constexpr (extended) {
        while (true) {
          if (is_large(t.current.series.bound())) {
            state<double> fast{t.current.n, t.current.j,
                               numbers::number_cast<C>(t.current.epsilon),
                               t.current.series.template cast<double>()};
            auto r = iterate(t, fast, detector);
            t.current = {fast.n, fast.j,
                         numbers::normalize(
                             numbers::number_cast<DeltaType>(fast.epsilon)),
                         fast.series.template cast<delta_real>()};
            if (r != result::change_type)
              return r;
          }
          auto r = iterate(t, t.current, detector);
          if (r != result::change_type)
            return r;
        }
      } else
        return iterate(t, t.current, detector);
    }

    // `s` is always accurate when this returns
    template <typename T>
    result iterate(const tile &t, state<T> &s,
                   interior_detector<power> &detector) {
      constexpr bool slow = !std::same_as<T, double>;
      using numbers::number_cast;

      const std::complex<T> delta = number_cast<std::complex<T>>(t.delta);
      const T radius =
          number_cast<T>(delta_real(t.radius) * tree.pixel_size);
      // These can underflow, but only if they are too small to matter
      const C fast_delta = number_cast<C>(t.delta);
      const double max_delta =
          magnitude_bound(fast_delta) + number_cast<double>(radius);
      const double max_z = std::sqrt(max_norm);
      const T tolerance(tree.options.tolerance);
      const auto &reference = tree.reference;
      const int last = static_cast<int>(reference.size()) - 1;
      const bool use_table = !tree.table.empty();

      T bound = s.series.bound();

      for (unsigned count = 1;; ++count) {
        const C fast_epsilon = number_cast<C>(s.epsilon);
        const C reference_z = reference[s.j];
        const C z = reference_z + fast_epsilon;
        const double fast_bound = number_cast<double>(bound);

        // Some points could escape. None of them have escaped already.
        if (magnitude_bound(z) + fast_bound >= max_z)
          return result::pixels;

        if (s.n >= detector.window_end() && !detector.next_window(s.n))
          return result::interior;

        if (const double norm = numbers::norm(z); detector.is_candidate(norm)) {
          perturbation_orbit<C, C, ReferenceOrbit> center{
              reference, fast_delta, s.n, s.j, fast_epsilon};
          if (detector.is_interior(center, norm))
            return result::interior;
          // Parts of the tile could be outside
          if (detector.found_cycle())
            return result::split;
        }

        if (count % 1024 == 0 && stop)
          return result::interior;

        state<T> next;
        const bilinear_step *step = nullptr;
        int length = 1;
        if (use_table)
          step = tree.table.lookup(
              s.j, magnitude_bound(fast_epsilon) + fast_bound, max_delta,
              tree.max_iterations - s.n, length);
        if (step) {
          const auto A = number_cast<std::complex<T>>(step->A),
                     B = number_cast<std::complex<T>>(step->B);
          next.series = s.series.scale(A);
          next.series.set(0, next.series[0] +
                                 std::complex<T>{B.real() * radius,
                                                 B.imag() * radius});
          next.epsilon = numbers::normalize(numbers::mul(A, s.epsilon) +
                                            numbers::mul(B, delta));
          ++statistics.tile_skips;
          detector.iterations_skipped(length - 1);
        } else {
          std::complex<T> precise_reference =
              number_cast<std::complex<T>>(reference_z);
          if constexpr (slow)
            if (small_orbit_values::is_small(reference_z))
              precise_reference =
                  number_cast<std::complex<T>>(reference.small_value(s.j));
          next.series = s.series.template step<power>(
              numbers::normalize(precise_reference + s.epsilon));
          next.series.set(0, next.series[0] + std::complex<T>{radius, T(0)});
          next.epsilon =
              numbers::normalize(ReferenceOrbit::calculation::step_epsilon(
                  precise_reference, s.epsilon, delta));
          length = 1;
          ++statistics.tile_steps;
        }
        next.n = s.n + length;
        next.j = s.j + length;

        const T next_bound = next.series.bound();
        // Also catches NaN
        if (!(next.series.tail() <= tolerance * next_bound))
          return result::split;

        if constexpr (extended && !slow)
          if (next_bound < min_double)
            return result::change_type;

        s = next;
        bound = next_bound;
        rebase(s, last);

        if constexpr (slow)
          if (is_large(bound))
            return result::change_type;
      }
    }

    // Goes back to the start of the reference orbit if the center is closer to
    // 0. The series is relative to the center so doesn't change.
    template <typename T> void rebase(state<T> &s, int last) {
      using numbers::number_cast;
      const C reference_z = tree.reference[s.j];
      std::complex<T> z;
      if (small_orbit_values::is_small(reference_z) && extended) {
        if constexpr (extended)
          z = numbers::normalize(
              number_cast<std::complex<T>>(tree.reference.small_value(s.j)) +
              s.epsilon);
      } else
        z = numbers::normalize(number_cast<std::complex<T>>(reference_z) +
                               s.epsilon);
      if (s.j == last || escaped(reference_z) || is_smaller(z, s.epsilon)) {
        s.epsilon = z;
        s.j = 0;
        ++statistics.tile_rebases;
      }
    }

    template <typename T>
    static bool is_smaller(const std::complex<T> &a, const std::complex<T> &b) {
      if constexpr (std::same_as<T, double>) {
        const double norm = numbers::norm(b);
        // The norms could underflow
        if (norm < 1e-280)
          return std::abs(a) < std::abs(b);
        return numbers::norm(a) < norm;
      } else
        return numbers::norm(a) < numbers::norm(b);
    }

    // Calls fn for each pixel that is needed, and then reports the points
    template <typename PixelFn>
    void for_each_pixel(const tile &t, PixelFn pixel) {
      const auto &a = t.area;
      points.clear();
      for (int y = a.y0; y < a.y1 && !stop; ++y)
        for (int x = a.x0; x < a.x1; ++x)
          if (needed[std::size_t(y) * tree.width + x])
            pixel(x, y);
      if (!points.empty())
        fn(std::span<const fractals::calculated_point>(points));
    }

    // Calls fn for each pixel that is needed, in squares of 2x2 pixels so that
    // neighbours are calculated together
    template <typename PixelFn>
    void for_each_square(const tile &t, PixelFn pixel) {
      const auto &a = t.area;
      points.clear();
      for (int y = a.y0; y < a.y1 && !stop; y += 2)
        for (int x = a.x0; x < a.x1; x += 2)
          for (int y1 = y; y1 < std::min(y + 2, a.y1); ++y1)
            for (int x1 = x; x1 < std::min(x + 2, a.x1); ++x1)
              if (needed[std::size_t(y1) * tree.width + x1])
                pixel(x1, y1);
    }

    void calculate_pixels(const tile &t) {
      if (t.current.n == 0 && tree.options.batch_pixels > 0)
        return start_pixels(t);
      if constexpr (extended) {
        // The usual calculation is much slower, because nearly every operation
        // needs to be normalized. A real pixel is a special case, which needs its
        // exact position.
        if (tree.options.batch_pixels > 0 && !tree.real_reference &&
            is_large(t.current.series.bound())) {
          const auto series = t.current.series.template cast<double>();
          const auto epsilon = numbers::number_cast<C>(t.current.epsilon);
          // These can underflow, but only if they are too small to matter
          const auto delta = numbers::number_cast<C>(t.delta);
          const double pixel_size =
              numbers::number_cast<double>(tree.pixel_size);
          for_each_square(t, [&](int x, int y) {
            const auto offset = tree.direction(
                std::complex<double>{double(x), double(y)} - t.area.center());
            const auto [distance, slope] = series.evaluate(offset / t.radius);
            const C e = epsilon + distance;
            if (!(magnitude_bound(e) > batch_type::min_start))
              return calculate_pixel(t, x, y);
            ++statistics.pixels;
            batch.push_back({x, y, t.current.n, t.current.j, e,
                             delta + offset * pixel_size, slope / t.radius,
                             t.current.n});
          });
          if (!points.empty())
            fn(std::span<const fractals::calculated_point>(points));
          return;
        }
      }
      for_each_square(t, [&](int x, int y) { calculate_pixel(t, x, y); });
      if (!points.empty())
        fn(std::span<const fractals::calculated_point>(points));
    }

    struct group_pixel {
      int x, y;
      int start; // See batch_pixel
    };

    // The state of a group of pixels. Epsilon and the derivative are divided by
    // pixel_size * 2^exponent, and delta is divided by pixel_size.
    struct scaled_group {
      int n = 1, j = 1, exponent = 0;
      std::array<C, pixel_lane_count> delta, epsilon, derivative;
    };

    // Adds all pixels to `batch`, from the beginning of their orbits
    void start_pixels(const tile &t) {
      if constexpr (extended) {
        std::array<group_pixel, pixel_lane_count> group;
        int count = 0;
        for_each_square(t, [&](int x, int y) {
          group[count++] = {x, y, 0};
          if (count == group.size()) {
            start_group({group.data(), group.size()});
            count = 0;
          }
        });
        if (count)
          start_group({group.data(), std::size_t(count)});
        if (!points.empty())
          fn(std::span<const fractals::calculated_point>(points));
      } else
        for_each_square(t, [&](int x, int y) {
          ++statistics.pixels;
          batch.push_back({x, y, 0, 0, {}, tree.get_delta({double(x), double(y)}),
                           {}, 0});
        });
    }

    /*
      Starts a few neighbouring pixels, until epsilon is large enough for a
      double. Before then, epsilon is so small that nearly every iteration is
      linear. So we can divide epsilon, delta and the derivative by the same
      scale, which is the size of a pixel multiplied by a power of 2. This is much
      faster than using DeltaType, which is only needed when the orbit is
      extremely close to 0.
    */
    void start_group(std::span<const group_pixel> group) {
      scaled_group s;
      for (std::size_t i = 0; i < group.size(); ++i) {
        s.delta[i] = get_pixel_delta(group[i]);
        s.epsilon[i] = s.delta[i];
        s.derivative[i] = 1;
      }
      statistics.pixels += group.size();
      if (!continue_group(s, group, true))
        for (auto [x, y, start] : group)
          start_slowly(x, y);
    }

    // The distance from the reference orbit, in pixels
    C get_pixel_delta(const group_pixel &p) const {
      return tree.direction(C{p.x - tree.ref_x, p.y - tree.ref_y}) +
             tree.pixel_offset;
    }

    // Continues pixels that are at the same place, and whose epsilon is about to
    // be too small for a double
    void resume_group(std::span<const batch_pixel> pixels) {
      std::array<group_pixel, pixel_lane_count> group;
      std::array<DeltaType, pixel_lane_count> epsilons, derivatives;
      const int count = static_cast<int>(pixels.size());
      scaled_group s;
      s.n = pixels[0].n;
      s.j = pixels[0].j;
      for (int i = 0; i < count; ++i) {
        const auto &p = pixels[i];
        group[i] = {p.x, p.y, p.start};
        s.delta[i] = get_pixel_delta(group[i]);
        epsilons[i] =
            numbers::normalize(numbers::number_cast<DeltaType>(p.epsilon));
        derivatives[i] =
            numbers::normalize(numbers::number_cast<DeltaType>(p.derivative));
      }
      set_scaled(s, epsilons, derivatives, count);
      if (!continue_group(s, {group.data(), pixels.size()}, false))
        for (auto &p : pixels)
          resume_pixel(p);
    }

    // `ready` is whether the pixels can be added to the batch before doing any
    // iterations. Returns false if this needs to be done another way.
    bool continue_group(scaled_group &s, std::span<const group_pixel> group,
                        bool ready) {
      using numbers::number_cast;
      const int count = static_cast<int>(group.size());
      const C *const values = tree.reference.data();
      const int last = static_cast<int>(tree.reference.size()) - 1;
      const double pixel_size = number_cast<double>(tree.pixel_size);
      double max_delta = 0;
      for (int i = 0; i < count; ++i)
        max_delta = std::max(max_delta, magnitude_bound(s.delta[i]));
      // This can underflow, but only if it's too small to matter
      max_delta *= pixel_size;

      for (; s.n < tree.max_iterations; ready = true) {
        double largest = 0;
        for (int i = 0; i < count; ++i)
          largest = std::max({largest, magnitude_bound(s.epsilon[i]),
                              magnitude_bound(s.derivative[i])});
        if (!std::isfinite(largest))
          return false;
        if (largest > 0x1p64) {
          const int shift = std::ilogb(largest);
          const double f = std::ldexp(1, -shift);
          for (int i = 0; i < count; ++i) {
            s.epsilon[i] *= f;
            s.derivative[i] *= f;
          }
          s.exponent += shift;
        }
        const double scale = number_cast<double>(
            tree.pixel_size * delta_real(1.0, s.exponent));
        double bound = 0, smallest = std::numeric_limits<double>::infinity();
        for (int i = 0; i < count; ++i) {
          const double size = magnitude_bound(s.epsilon[i]) * scale;
          bound = std::max(bound, size);
          smallest = std::min(smallest, size);
        }

        // Some pixels could still be extremely close to the reference orbit
        if (ready && s.j != last && bound > 0x1p-780 &&
            !(smallest > batch_type::min_start))
          return false;
        if (ready && s.j != last && smallest > batch_type::min_start) {
          for (int i = 0; i < count; ++i)
            batch.push_back({group[i].x, group[i].y, s.n, s.j,
                             s.epsilon[i] * scale, s.delta[i] * pixel_size,
                             s.derivative[i] * scale, group[i].start});
          return true;
        }

        int length = 1;
        C A, B;
        const double size = magnitude_bound(values[s.j]);
        if (const auto *step =
                s.j == last ? nullptr
                            : tree.table.lookup(s.j, bound, max_delta,
                                                tree.max_iterations - s.n,
                                                length)) {
          A = step->A;
          B = step->B;
        } else if (s.j == last || size < 0x1p-950 || bound > 0x1p-60 * size) {
          // Either this isn't linear, or a double isn't precise enough, or it goes
          // back to the start of the reference orbit
          if (!careful_step(s, group))
            return false;
          continue;
        } else {
          length = 1;
          A = double(power) * numbers::pow<power - 1>(values[s.j]);
          B = 1;
        }
        // If this underflows then delta is too small to matter, because B is never
        // much larger than A
        B *= std::ldexp(1, -s.exponent);
        for (int i = 0; i < count; ++i) {
          s.epsilon[i] =
              numbers::mul(A, s.epsilon[i]) + numbers::mul(B, s.delta[i]);
          s.derivative[i] = numbers::mul(A, s.derivative[i]) + B;
        }
        s.n += length;
        s.j += length;
      }
      for (auto &p : group)
        points.push_back({p.x, p.y, {0, 0, 0}});
      return true;
    }

    // One iteration without any approximations, using DeltaType. Returns false if
    // the pixels can't be continued together.
    bool careful_step(scaled_group &s,
                      std::span<const group_pixel> group) {
      using numbers::number_cast, numbers::normalize;
      const int count = static_cast<int>(group.size());
      const int last = static_cast<int>(tree.reference.size()) - 1;
      const delta_real scale = tree.pixel_size * delta_real(1.0, s.exponent);
      const auto multiply = [](const C &x, const delta_real &y) {
        return normalize(
            DeltaType{delta_real(x.real()) * y, delta_real(x.imag()) * y});
      };
      std::array<DeltaType, pixel_lane_count> epsilons, derivatives;
      int next_j = 0;
      for (int i = 0; i < count; ++i) {
        auto epsilon = multiply(s.epsilon[i], scale);
        const C Z = tree.reference[s.j];
        const DeltaType z = normalize(
            (small_orbit_values::is_small(Z)
                 ? number_cast<DeltaType>(tree.reference.small_value(s.j))
                 : number_cast<DeltaType>(Z)) +
            epsilon);
        int j = s.j;
        if (j == last || numbers::norm(z) < numbers::norm(epsilon)) {
          epsilon = z;
          j = 0;
        }
        perturbation_orbit<C, DeltaType, ReferenceOrbit> orbit{
            tree.reference,
            tree.get_delta({double(group[i].x), double(group[i].y)}), s.n, j,
            epsilon};
        if (numbers::norm(*orbit) > max_norm)
          return false;
        orbit_derivative<DeltaType> derivative(
            tree.pixel_size, multiply(s.derivative[i], scale));
        derivative.step(orbit);
        ++orbit;
        if (i > 0 && orbit.reference_iteration() != next_j)
          return false;
        next_j = orbit.reference_iteration();
        epsilons[i] = orbit.epsilon;
        derivatives[i] = *derivative;
      }
      ++s.n;
      s.j = next_j;
      set_scaled(s, epsilons, derivatives, count);
      return true;
    }

    // Chooses the scale of a group
    void set_scaled(scaled_group &s, std::span<const DeltaType> epsilons,
                    std::span<const DeltaType> derivatives, int count) const {
      int exponent = std::numeric_limits<int>::min();
      for (int i = 0; i < count; ++i)
        for (const auto &x : {epsilons[i], derivatives[i]})
          for (const auto &part : {x.real(), x.imag()})
            if (part.mantissa() != 0)
              exponent = std::max(exponent, part.exponent());
      const int pixel_exponent = tree.pixel_size.exponent();
      s.exponent = exponent > pixel_exponent ? exponent - pixel_exponent : 0;
      const delta_real scale = tree.pixel_size * delta_real(1.0, s.exponent);
      const auto divide = [&](const DeltaType &x) {
        return C{numbers::number_cast<double>(x.real() / scale),
                 numbers::number_cast<double>(x.imag() / scale)};
      };
      for (int i = 0; i < count; ++i) {
        s.epsilon[i] = divide(epsilons[i]);
        s.derivative[i] = divide(derivatives[i]);
      }
    }

    // Starts a pixel using DeltaType
    void start_slowly(int x, int y) {
      perturbation_orbit<C, DeltaType, ReferenceOrbit> z{
          tree.reference, tree.get_delta({double(x), double(y)})};
      orbit_derivative<DeltaType> derivative(tree.pixel_size);
      resume_pixel(x, y, 0, z, derivative);
    }

    // Calculates a pixel, or adds it to `batch`
    void calculate_pixel(const tile &t, int x, int y) {
      const std::complex<double> position{double(x), double(y)};
      const auto u =
          tree.direction(position - t.area.center()) / t.radius;
      const auto [distance, slope] = t.current.series.evaluate(u);
      const auto delta = tree.get_delta(position);
      auto epsilon = numbers::normalize(t.current.epsilon + distance);
      // The orbit of a real number stays on the real axis, but the imaginary
      // parts of the tile and the series don't cancel exactly. This matters
      // because points next to the axis can escape when those on it don't.
      if (tree.real_reference && delta.imag() == delta_real(0))
        epsilon = DeltaType{epsilon.real(), delta_real(0)};
      const delta_real scale(1 / t.radius);
      orbit_derivative<DeltaType> derivative(
          tree.pixel_size,
          numbers::normalize(
              DeltaType{slope.real() * scale, slope.imag() * scale}));
      perturbation_orbit<C, DeltaType, ReferenceOrbit> z{
          tree.reference, delta, t.current.n, t.current.j, epsilon};
      ++statistics.pixels;
      if (tree.options.batch_pixels > 0) {
        const auto epsilon = numbers::number_cast<C>(z.epsilon);
        if (!extended || magnitude_bound(epsilon) > batch_type::min_start) {
          batch.push_back({x, y, z.iteration(), z.reference_iteration(), epsilon,
                           numbers::number_cast<C>(z.get_delta()),
                           numbers::number_cast<C>(*derivative), t.current.n});
          return;
        }
        return resume_pixel(x, y, t.current.n, z, derivative);
      }
      finish_pixel(x, y, t.current.n, z, derivative);
    }

    void finish_pixel(int x, int y, int start,
                      perturbation_orbit<C, DeltaType, ReferenceOrbit> &z,
                      orbit_derivative<DeltaType> &derivative) {
      if (iterate_until_escaped(z, tree.max_iterations, max_norm, &tree.table,
                                nullptr, derivative)) {
        add_escaped(x, y, start, z.iteration(), *z,
                    numbers::number_cast<C>(*derivative));
      } else
        points.push_back({x, y, {0, 0, 0}});
    }

    void add_escaped(int x, int y, int start, int iteration, const C &z,
                     const C &derivative) {
      statistics.shared_iterations += start;
      statistics.total_iterations += iteration;
      points.push_back({x, y, tree.get_value(z, iteration, derivative)});
    }

    // Continues a pixel that can't be calculated using a double. This is slow, so
    // it's added to the next batch as soon as possible, which is usually after
    // a few steps. Always does at least one.
    void resume_pixel(int x, int y, int start,
                      perturbation_orbit<C, DeltaType, ReferenceOrbit> &z,
                      orbit_derivative<DeltaType> &derivative) {
      struct {
        void iterations_skipped(int) {}
      } no_detector;
      // This can underflow, but only if it's too small to matter
      const double delta =
          magnitude_bound(numbers::number_cast<C>(z.get_delta()));
      C epsilon;
      do {
        if (numbers::norm(*z) > max_norm)
          return add_escaped(x, y, start, z.iteration(), *z,
                             numbers::number_cast<C>(*derivative));
        if (z.iteration() >= tree.max_iterations) {
          points.push_back({x, y, {0, 0, 0}});
          return;
        }
        advance_orbit<C>(z, derivative, no_detector, &tree.table, delta,
                         tree.max_iterations, nullptr);
        epsilon = numbers::number_cast<C>(z.epsilon);
      } while (extended && !(magnitude_bound(epsilon) > batch_type::min_start));
      batch.push_back({x, y, z.iteration(), z.reference_iteration(), epsilon,
                       numbers::number_cast<C>(z.get_delta()),
                       numbers::number_cast<C>(*derivative), start});
    }

    void resume_pixel(const batch_pixel &p) {
      if (stop)
        return;
      using numbers::number_cast, numbers::normalize;
      perturbation_orbit<C, DeltaType, ReferenceOrbit> z{
          tree.reference, tree.get_delta({double(p.x), double(p.y)}), p.n, p.j,
          normalize(number_cast<DeltaType>(p.epsilon))};
      orbit_derivative<DeltaType> derivative(
          tree.pixel_size, normalize(number_cast<DeltaType>(p.derivative)));
      resume_pixel(p.x, p.y, p.start, z, derivative);
    }

    using batch_type = pixel_batch<ReferenceOrbit, extended>;

    void resume_unfinished() {
      for (std::size_t first = 0, count; first < unfinished.size() && !stop;
           first += count) {
        const auto &p = unfinished[first];
        count = 1;
        if constexpr (extended) {
          while (count < pixel_lane_count && first + count < unfinished.size() &&
                 unfinished[first + count].n == p.n &&
                 unfinished[first + count].j == p.j)
            ++count;
          resume_group({&p, count});
        } else
          resume_pixel(p);
      }
      unfinished.clear();
    }

    void calculate_batch() {
      points.clear();
      batch_type calculation(tree.reference,
                             numbers::number_cast<double>(tree.pixel_size),
                             tree.max_iterations, max_norm,
                             tree.options.min_direct_pixel);
      using outcome = typename batch_type::outcome;
      current_batch.swap(batch);
      batch.clear();
      calculation.calculate(
          current_batch, stop, [&](const batch_pixel &p, const C &z, outcome result) {
            if (result == outcome::escaped)
              add_escaped(p.x, p.y, p.start, p.n, z, p.derivative);
            else if (result == outcome::interior)
              points.push_back({p.x, p.y, {0, 0, 0}});
            else
              unfinished.push_back(p);
          });
      resume_unfinished();
      if (!points.empty())
        fn(std::span<const fractals::calculated_point>(points));
    }
  };
};

/*
  An older experiment: a tree of linear approximations that stores every
  iteration of every branch, and always divides down to a fixed size. Only used by
  the tests.
*/


template <complex DeltaType> DeltaType topleft(DeltaType radius) {
  return radius * -0.5;
}
template <complex DeltaType> DeltaType topright(DeltaType radius) {
  return std::conj(radius) * 0.5;
}

template <complex DeltaType> DeltaType bottomleft(DeltaType radius) {
  return -topright(radius);
}

template <complex DeltaType> DeltaType bottomright(DeltaType radius) {
  return radius * 0.5;
}

// A type of perturbation orbit that supports
// "jump forward N steps"
template <complex LowPrecisionType, complex DeltaType, complex TermType,
          RandomAccessOrbit ReferenceOrbit>
class orbit_branch {
public:
  /*
  TODO:
  Remove TermType and just use DeltaType
  Don't store final and base epsilon as they are in entries
  */

  using debug_orbit =
      perturbation_orbit<LowPrecisionType, DeltaType, ReferenceOrbit>;

  using reference_orbit_type = ReferenceOrbit;
  const ReferenceOrbit &reference_orbit;
  // Relative to the reference orbit
  DeltaType delta_from_reference, delta_from_parent;

  std::shared_ptr<const orbit_branch> parent;
  int base_iteration;

  struct entry {
    DeltaType epsilon_from_reference; // dz from the primary reference orbit
    DeltaType A, B; // Bilinear coefficients from the secondary orbit
    int j; // The index of the reference orbit (wrapped using Zhouran's device)
  };

  // ?? Do we even need to store all entries ?? For regions
  // that definitely don't escape, we can just skip this right?
  // We can probably throw this away and recompute it if needed.
  std::vector<entry> entries;

  using primary_orbit =
      perturbation_orbit<LowPrecisionType, DeltaType, ReferenceOrbit>;

  /*
    Same idea as get_epsilon_1, except that we'll recompute epsilon at each
    step.
  */
  std::pair<DeltaType, int> get_epsilon_2(int i,
                                          DeltaType delta_reference) const {

    if (i < base_iteration) {
      return parent->get_epsilon_2(i, delta_reference);
    } else if (parent) {

      if (size() == 0)
        return parent->get_epsilon_2(i, delta_reference);

      auto &entry = entries[i - base_iteration];
      auto epsilon = parent->get_epsilon_2(base_iteration, delta_reference);
      return std::make_pair(
          entry.A * (epsilon.first - entries[0].epsilon_from_reference) +
              entry.B * (delta_reference - delta_from_reference) +
              entry.epsilon_from_reference,
          entry.j);
    } else {
      assert(base_iteration == 0);
      auto &entry = entries[i - base_iteration];
      return std::make_pair(
          entry.B * delta_reference + entry.epsilon_from_reference, entry.j);
    }
  }

  // Fully precise version of the previous, for reference
  DeltaType get_epsilon_3(int i, DeltaType delta_to_reference) const {
    primary_orbit orbit(reference_orbit, delta_to_reference);
    while (i > 0) {
      i--;
      ++orbit;
    }
    return std::make_pair(orbit.epsilon, i);
  }

  std::pair<DeltaType, int> get_epsilon(int i,
                                        DeltaType delta_reference) const {
    // Select which algorithm to use
    return get_epsilon_2(i, delta_reference);
  }

  int get_escape_iterations(DeltaType d, int max_iterations,
                            int &skipped) const {

    auto i = size() + base_iteration;
    skipped = i;
    auto e = get_epsilon(i, d);

    int j = e.second;
    auto z = e.first + reference_orbit[j];

    if (!escaped(z)) {
      perturbation_orbit<LowPrecisionType, DeltaType, ReferenceOrbit> orbit(
          reference_orbit, d, i, e.second, e.first);

      while (!escaped(*orbit) && i < max_iterations) {
        i++;
        ++orbit;
      }
      if (i == max_iterations)
        i = 0;
      return i;
    } else {
      // Conclusion: We probably don't need to store all the vectors after all
      return 0;
      int min = 0;
      int max = i;
      while (min < max) {
        int mid = (min + max) / 2;
        auto e = get_epsilon(mid, d);
        auto z = e.first + reference_orbit[e.second];
        if (escaped(z))
          max = mid;
        else
          min = mid + 1;
      }
      return min;
    }

    return 0;
  }

  // Keep this here for testing/debugging
  int get_escape_iterations_naive(DeltaType d, int max_iterations) const {

    perturbation_orbit<LowPrecisionType, DeltaType, ReferenceOrbit> orbit(
        reference_orbit, d);
    int i = 0;

    while (!escaped(*orbit) && i < max_iterations) {
      ++i;
      ++orbit;
    }
    if (i == max_iterations)
      i = 0;

    return i;
  }

  int size() const { return entries.size() - 1; }

  // Create the root, and populate it as far as it will go
  orbit_branch(const ReferenceOrbit &reference_orbit, DeltaType radius,
               int max_iterations, std::atomic<bool> &stop)
      : reference_orbit(reference_orbit), base_iteration(0) {
    delta_from_reference = 0;

    DeltaType epsilon = 0;
    int j = 0;

    extend_series(j, epsilon, numbers::norm(radius), max_iterations, stop);
  }

  using delta_size = typename DeltaType::value_type;

  void extend_series(int j, DeltaType epsilon, auto norm_delta,
                     int max_iterations, std::atomic<bool> &stop) {

    DeltaType A{1}, B{0};

    DeltaType local_epsilon{0}, local_A{1}, local_B{0};
    LowPrecisionType local_z;

    LowPrecisionType z;

    // Tweak to add extra inaccuracy
    constexpr auto system_epsilon = // 1e-6;
        std::numeric_limits<typename DeltaType::value_type>::epsilon();
    constexpr auto system_epsilon_squared = system_epsilon * system_epsilon;

    using size_type = typename DeltaType::value_type;
    delta_size max_norm_A, max_norm_B;
    delta_size max_parent_epsilon = parent ? parent->max_epsilon : size_type{0};
    // auto modulus_delta = std::sqrt(norm_delta);

    do {
      z = reference_orbit[j];
      local_z = z + epsilon;

      entries.push_back({epsilon, A, B, j});

      // The A and B terms are for linearization around this orbit
      // Meanwhile, we're also computing our own orbit using perturbation theory
      A = 2 * DeltaType{local_z} * A;
      B = 2 * DeltaType{local_z} * B + DeltaType{1, 0};

      epsilon = 2 * z * epsilon +
                epsilon * epsilon + /* ?? Delete this term surely final_epsilon
                                     * final_epsilon + */
                delta_from_reference;
      j++;

      auto norm_z = numbers::norm(local_z);

      if (norm_z == 0)
        norm_z = 1;

      // Zhuoran's device
      if (j >= reference_orbit.size() - 1 || escaped(reference_orbit[j]) ||
          norm_z < numbers::norm(epsilon)) {
        epsilon = z;
        j = 0;
      }

      max_norm_A = 2 * system_epsilon_squared * norm_z /
                   (max_parent_epsilon * max_parent_epsilon);

      max_norm_B = system_epsilon_squared * norm_z / norm_delta;

    } while (!stop && !escaped(local_z) &&
             entries.size() + base_iteration < max_iterations &&
             norm(A) < max_norm_A && norm(B) < max_norm_B);

    max_epsilon = std::sqrt(norm_delta) * std::sqrt(numbers::norm(B));

    if (!parent || !parent->parent) {
      std::cout << "||∂|| = " << norm_delta;
      std::cout << ", Size = " << size() << ", Norm A = " << norm(A)
                << ", max norm A = " << max_norm_A << ", Norm B = " << norm(B)
                << ", max norm B = " << max_norm_B << std::endl;
    }
    // std::cout << max_epsilon << std::endl;

    if (parent)
      max_epsilon += std::sqrt(norm(A)) * parent->max_epsilon;
  }

  // Note our calculation for this is bogus !!
  delta_size max_epsilon;

  // Creates a branch, and populates it as far as it will go
  orbit_branch(const std::shared_ptr<const orbit_branch> &parent,
               DeltaType delta_from_parent, int max_iterations,
               std::atomic<bool> &stop)
      : reference_orbit(parent->reference_orbit), parent(parent),
        delta_from_parent(delta_from_parent),
        base_iteration(parent->base_iteration + parent->size()) {
    delta_from_reference = parent->delta_from_reference + delta_from_parent;
    // What is our epsilon at the b
    // base_epsilon =
    DeltaType epsilon =
        parent->get_epsilon(base_iteration, delta_from_reference).first;
    // The first iteration of this branch is the size() iteration from the
    // parent branch
    int j = parent->entries[parent->size()].j;

    extend_series(j, epsilon, numbers::norm(delta_from_parent), max_iterations,
                  stop);
  }
};

template <typename Branch, complex DeltaType, typename Fn>
void compute_tree(int x0, int y0, int x1, int y1,
                  const std::shared_ptr<Branch> &branch,
                  DeltaType branch_radius, int max_iterations,
                  std::atomic<bool> &stop, Fn fn) {
  if (stop)
    return;
  const int min = 32; // TODO: 8 probably

  if (x1 - x0 < min || y1 - y0 < min) {
    for (int j = y0; j < y1; ++j)
      for (int i = x0; i < x1; ++i) {
        DeltaType delta{(2.0 * double(i - x0) / double(x1 - x0) - 1.0) *
                            branch_radius.real(),
                        (2.0 * double(j - y0) / double(y1 - y0) - 1.0) *
                            branch_radius.imag()};
        int skipped = 0;
        auto iterations = branch->get_escape_iterations(
            delta + branch->delta_from_reference, max_iterations, skipped);
        fn(i, j, iterations, skipped);
      }

    // Compute each pixel individually
  } else {
    // Call recursively with 4 more branches
    int mx = (x0 + x1) / 2;
    int my = (y0 + y1) / 2;
    auto new_radius = branch_radius * 0.5;

    compute_tree(x0, y0, mx, my,
                 std::make_shared<Branch>(branch, topleft(branch_radius),
                                          max_iterations, stop),
                 new_radius, max_iterations, stop, fn);

    compute_tree(mx, y0, x1, my,
                 std::make_shared<Branch>(branch, topright(branch_radius),
                                          max_iterations, stop),
                 new_radius, max_iterations, stop, fn);

    compute_tree(x0, my, mx, y1,
                 std::make_shared<Branch>(branch, bottomleft(branch_radius),
                                          max_iterations, stop),
                 new_radius, max_iterations, stop, fn);

    compute_tree(mx, my, x1, y1,
                 std::make_shared<Branch>(branch, bottomright(branch_radius),
                                          max_iterations, stop),
                 new_radius, max_iterations, stop, fn);
  }
}
} // namespace mandelbrot
