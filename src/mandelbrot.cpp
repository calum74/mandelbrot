// This is an implementation of the classic Mandelbrot set fractal.

#include "mandelbrot.hpp"
#include "generate_fractal.hpp"
#include "orbit.hpp"
#include "orbit_manager.hpp"
#include "orbit_tree.hpp"

// Calculate the Mandelbrot set using perturbations, and bilinear approximation
// to skip iterations. The algorithms are implemented in orbit.hpp and
// bilinear_table.hpp. The class is templated so that we can configure the data
// types for higher resolution rendering if required.
template <numbers::complex LowPrecisionType, numbers::complex DeltaType,
          numbers::complex HighPrecisionType,
          mandelbrot::Calculation Calculation>
class PerturbatedMandelbrotCalculation : public fractals::fractal_calculation {
public:
  using SmallReal = typename LowPrecisionType::value_type;
  using DeltaReal = typename DeltaType::value_type;
  using HighPrecisionReal = typename HighPrecisionType::value_type;

  using reference_orbit_type =
      mandelbrot::basic_orbit<HighPrecisionType, Calculation>;

  static constexpr int power = Calculation::order;

  HighPrecisionType center;

  void initialize(const view_coords &c, int w, int h,
                  std::atomic<bool> &stop) override {

    max_iterations = c.max_iterations;
    points_calculated = total_iterations = skipped_iterations = 0;

    fractals::plane<HighPrecisionReal, DeltaReal> new_coords(c, w, h);

    coords = new_coords;
    const double cos = numbers::number_cast<double>(coords.cos),
                 sin = numbers::number_cast<double>(coords.sin);
    column_direction = {cos, sin};
    row_direction = numbers::number_cast<double>(coords.dy / coords.dx) *
                    std::complex<double>{-sin, cos};
    ref_x = w / 2;
    ref_y = h / 2;
    shift_x = shift_y = 0;

    // If we stop here, then the orbits are still relative to the old center
    if (stop)
      return;

    // This isn't exactly the center of the view, because the size of a pixel is
    // rounded. The difference matters after zooming in a long way.
    auto reference = coords(ref_x, ref_y);
    const HighPrecisionType new_center{reference.x, reference.y};
    auto delta = numbers::number_cast<DeltaType>(new_center - center);
    center = new_center;

    reference_orbit_type init(center);

    auto bounds = coords.bounds();
    orbits.new_view(
        delta, DeltaType{DeltaReal(0.5) * bounds.x, DeltaReal(0.5) * bounds.y},
        init, max_iterations, stop);
  }

  // Are the given coordinates valid. Use this to select a different
  // implementation for different resolutions.
  // The call to `valid_precision` checks the size of the radius relative to
  // the size of a BigReal to make sure we have sufficient accuracy. There is no
  // upper limit, because the last implementation, which is by far the slowest, is
  // used if none of them are valid.
  static bool valid_for(const view_coords &c) {
    return numbers::valid_precision(number_cast<HighPrecisionReal>(c.r));
  }

  // The initial coordinates to view the Mandelbrot set.
  // Also specify the number of iterations (500).
  static view_coords initial_coords() {
    return {Calculation::order > 2 ? 0.0 : -0.5, 0.0, 2, 500};
  }

  double average_iterations() const override {
    return points_calculated ? double(total_iterations) / points_calculated : 0;
  }

  double average_skipped() const override {
    return points_calculated ? double(skipped_iterations) / points_calculated
                             : 0;
  }

  // Calculates a single point of the fractal, at position (x,y).
  // Look up the actual coordinates (or in this case, the delta from the
  // center (ref_x, ref_y)) from the plane.
  double calculate(int x, int y) const override {
    mandelbrot::no_derivative derivative;
    return calculate(x, y, derivative, [](const auto &, double) {});
  }

  // The depth is n + 1 - log(log|z|)/log(N) + constant, and moving the point by
  // dc changes z by z'.dc, where z' is the derivative. This changes log|z| by
  // the real part of z'.dc/z.
  fractals::sloping_value calculate_slope(int x, int y) const override {
    mandelbrot::orbit_derivative<DeltaType> derivative(coords.dx);
    fractals::sloping_value result{0, 0, 0};
    result.value = calculate(x, y, derivative, [&](const auto &z,
                                                   double log_z) {
      const auto w = numbers::number_cast<std::complex<double>>(*derivative) /
                     numbers::number_cast<std::complex<double>>(z);
      const double scale = -1.0 / (log_z * std::log(double(power)));
      const double dx = scale * (w * column_direction).real();
      const double dy = scale * (w * row_direction).real();
      // This could only overflow if the point is practically in the set
      if (std::isfinite(float(dx)) && std::isfinite(float(dy))) {
        result.dx = float(dx);
        result.dy = float(dy);
      }
    });
    return result;
  }

  // Uses an orbit tree
  bool calculate_tiles(
      std::span<const char> needed, int threads, const std::atomic<bool> &stop,
      const std::function<void(std::span<const fractals::calculated_point>)>
          &fn,
      fractals::tile_method method) const override {
    // If initialize() was stopped, then there might not be a reference orbit
    if (stop)
      return true;
    mandelbrot::orbit_tree_options options;
    options.threads = threads;
    options.share_iterations = method == fractals::tile_method::shared;
    orbits.with_reference([&](const auto &reference, const DeltaType &delta) {
      const mandelbrot::orbit_tree<LowPrecisionType, DeltaType, 16,
                                   std::decay_t<decltype(reference)>>
          tree(reference, coords, ref_x - shift_x, ref_y - shift_y,
               DeltaType{} - delta, max_iterations, options);
      const auto statistics = tree.calculate(1 << 16, needed, stop, fn);
      points_calculated += statistics.pixels + statistics.interior_pixels;
      total_iterations += statistics.total_iterations;
      skipped_iterations += statistics.shared_iterations;
    });
    return true;
  }

private:
  // Calls on_escape(z, log|z|) if the point isn't in the set
  template <typename Derivative, typename Fn>
  double calculate(int x, int y, Derivative &derivative, Fn on_escape) const {
    auto z = orbits.lookup(get_delta(x + shift_x, y + shift_y));

    points_calculated.fetch_add(1, std::memory_order_relaxed);
    long skipped = 0;
    const bool escaped = mandelbrot::iterate_until_escaped(
        z, max_iterations, SmallReal(1 << 16),
        &z.reference->get_bilinear_table(), &skipped,
        derivative);
    if (!escaped)
      return 0;

    skipped_iterations.fetch_add(skipped, std::memory_order_relaxed);
    total_iterations.fetch_add(z.iteration(), std::memory_order_relaxed);

    // This calculation creates a "fractional" iteration
    // used for smoother rendering.
    auto zn = log2(numbers::norm(*z));
    auto nu = log2(zn) / log2(Calculation::order);
    on_escape(*z, 0.5 * zn * std::log(2.0));
    return z.iteration() + 1 - nu;
  }

public:

  void set_grid_shift(double x, double y) override {
    shift_x = x;
    shift_y = y;
  }

  double distance_between_matches(double x1, double y1, double x2, double y2,
                                  std::atomic<bool> &stop) const override {
    auto z1 = orbits.lookup(get_delta(x1, y1));
    auto z2 = orbits.lookup(get_delta(x2, y2));

    // The derivative of z2, relative to its position in pixels. We only need its
    // magnitude, so ignore any rotation.
    const DeltaType pixel{coords.dx, DeltaReal(0)};
    DeltaType derivative{};
    double result = std::numeric_limits<double>::infinity();

    // When the orbits have merged, the distance between them divided by the
    // derivative is the distance between the points. The orbits can separate
    // and merge several times, but only the last time matters.
    constexpr double merged = 1e-3;
    while (!stop && z2.iteration() < max_iterations) {
      derivative = numbers::normalize(
          DeltaType{DeltaReal(power), DeltaReal(0)} *
              numbers::pow<power - 1>(z2.small_value()) *
              derivative +
          pixel);
      ++z1;
      ++z2;
      auto difference = *z1 - *z2;
      auto difference_norm = numbers::norm(difference);
      if (difference_norm < merged * merged) {
        auto n = numbers::norm(derivative);
        // This can underflow
        if (n > DeltaReal(0))
          result = std::sqrt(numbers::number_cast<double>(
              numbers::number_cast<DeltaReal>(difference_norm) / n));
      }
      if (mandelbrot::escaped(*z1) || mandelbrot::escaped(*z2))
        break;
    }
    return result;
  }

private:
  // The position of a pixel relative to the reference orbit
  DeltaType get_delta(double x, double y) const {
    auto delta = coords.get_delta(x - ref_x, y - ref_y);
    return {delta.x, delta.y};
  }

  // For average_iterations() and average_skipped(). Points are calculated by
  // several threads. The iterations only include points that escape.
  mutable std::atomic<long> points_calculated = 0;
  mutable std::atomic<long> total_iterations = 0;
  mutable std::atomic<long> skipped_iterations = 0;

  // The maximum number of iterations. Points that take longer are assumed to be
  // in the set.
  int max_iterations;

  // A mapping from points in the image to points in the complex plane.
  fractals::plane<HighPrecisionReal, DeltaReal> coords;

  // How far to move for the next column or row, relative to coords.dx
  std::complex<double> column_direction, row_direction;

  // Where in the image the reference orbit is.
  // Currently always at the center of the image.
  int ref_x, ref_y;

  // See set_grid_shift()
  double shift_x = 0, shift_y = 0;

  // The calculated reference orbit, together with a table for skipping
  // iterations.
  mandelbrot::orbit_manager<LowPrecisionType, DeltaType, reference_orbit_type>
      orbits;
};

// Configure a Mandelbrot set fractal based on its power and precision.
template <int Power> struct mandelbrot_generator {
  template <int Precision> struct precision {

    // The different numerical types we need.
    // Uses the helper type `fractals::complex_number` to specify a complex
    // number of the desired precision.
    using low_precision_type = numbers::complex_number<48, 0, 0>;
    // When the reference orbit is too short, epsilon is reset to the value of
    // the orbit itself, so it needs the same precision as low_precision_type.
    using delta_type = numbers::complex_number<48, -2 * Precision, 0>;
    using high_precision_type = numbers::complex_number<Precision, 0, 0>;

    // The equations we need
    using calculation_type = mandelbrot::mandelbrot_calculation<Power>;

    using type =
        PerturbatedMandelbrotCalculation<low_precision_type, delta_type,
                                         high_precision_type, calculation_type>;
  };
};

const fractals::fractal &mandelbrot_fractal =
    fractals::generate_fractal<mandelbrot_generator<2>>("Mandelbrot set",
                                                        "mandelbrot");

const fractals::fractal &mandelbrot3_fractal =
    fractals::generate_fractal<mandelbrot_generator<3>>(
        "Cubic Mandelbrot (power 3)");

const fractals::fractal &mandelbrot4_fractal =
    fractals::generate_fractal<mandelbrot_generator<4>>("Mandelbrot (power 4)");

const fractals::fractal &mandelbrot5_fractal =
    fractals::generate_fractal<mandelbrot_generator<5>>("Mandelbrot (power 5)");

const fractals::fractal &mandelbrot6_fractal =
    fractals::generate_fractal<mandelbrot_generator<6>>("Mandelbrot (power 6)");

const fractals::fractal &mandelbrot7_fractal =
    fractals::generate_fractal<mandelbrot_generator<7>>("Mandelbrot (power 7)");
