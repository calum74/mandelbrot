// This is an implementation of the classic Mandelbrot set fractal.

#include "mandelbrot.hpp"
#include "generate_fractal.hpp"
#include "orbit.hpp"
#include "orbit_manager.hpp"

// Calculate the Mandelbrot set using perturbations and
// Taylor series to skip iterations. The algorithms are implemented in
// orbit.hpp. The class is templated so that we can configure the data types
// for higher resolution rendering if required.
template <numbers::complex LowPrecisionType, numbers::complex DeltaType,
          numbers::complex TermType, numbers::complex HighPrecisionType,
          mandelbrot::Calculation Calculation, int Terms, int TermPrecision1,
          int TermPrecision2, int NumOrbits>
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

    auto new_center = HighPrecisionType{number_cast<HighPrecisionReal>(c.x),
                                        number_cast<HighPrecisionReal>(c.y)};

    fractals::plane<HighPrecisionReal, DeltaReal> new_coords(c, w, h);

    coords = new_coords;
    ref_x = w / 2;
    ref_y = h / 2;
    shift_x = shift_y = 0;

    // If we stop here, then the orbits are still relative to the old center
    if (stop)
      return;

    auto delta = numbers::number_cast<DeltaType>(new_center - center);
    center = new_center;

    auto reference = coords(ref_x, ref_y);
    reference_orbit_type init(HighPrecisionType{reference.x, reference.y});

    auto bounds = coords.bounds();
    orbits.new_view(
        delta, DeltaType{DeltaReal(0.5) * bounds.x, DeltaReal(0.5) * bounds.y},
        NumOrbits, init, max_iterations, stop, bilinear);
  }

  void enable_bilinear(bool enabled) override { bilinear = enabled; }

  // Are the given coordinates valid. Use this to prevent zooming out too far
  // or to select a different implementation for different resolutions.
  // The call to `valid_precision` checks the size of the radius relative to
  // the size of a BigReal to make sure we have sufficient accuracy.
  static bool valid_for(const view_coords &c) {
    return c.r <= 2 &&
           numbers::valid_precision(number_cast<HighPrecisionReal>(c.r));
  }

  // The initial coordinates to view the Mandelbrot set.
  // Also specify the number of iterations (500).
  static view_coords initial_coords() {
    return {Calculation::order > 2 ? 0.0 : -0.5, 0.0, 2, 500};
  }

  mutable long skipped_iterations = 0;
  mutable long points_calculated = 0;
  mutable long total_iterations = 0;

  double average_iterations() const override {
    return double(total_iterations) / points_calculated;
  }

  double average_skipped() const override {
    return double(skipped_iterations) / points_calculated;
  }

  mutable std::atomic<int> iterations_skipped;

  // Calculates a single point of the fractal, at position (x,y).
  // Look up the actual coordinates (or in this case, the delta from the
  // center (ref_x, ref_y)) from the plane.
  double calculate(int x, int y) const override {
    auto z = orbits.lookup(get_delta(x + shift_x, y + shift_y), max_iterations,
                           true);

    points_calculated++;
    long skipped = z.iteration();
    const bool escaped = mandelbrot::iterate_until_escaped(
        z, max_iterations, SmallReal(1 << 16),
        bilinear ? &z.reference->get_bilinear_table() : nullptr, &skipped);
    skipped_iterations += skipped;
    if (!escaped)
      return 0;

    total_iterations += z.iteration();

    // This calculation creates a "fractional" iteration
    // used for smoother rendering.
    auto zn = log2(numbers::norm(*z));
    auto nu = log2(zn) / log2(Calculation::order);
    return z.iteration() + 1 - nu;
  }

  void set_grid_shift(double x, double y) override {
    shift_x = x;
    shift_y = y;
  }

  double distance_between_matches(double x1, double y1, double x2, double y2,
                                  std::atomic<bool> &stop) const override {
    auto z1 = orbits.lookup(get_delta(x1, y1), max_iterations, false);
    auto z2 = orbits.lookup(get_delta(x2, y2), max_iterations, false);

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

  // The maxumum number of iterations / bailout value.
  int max_iterations;

  // See enable_bilinear()
  bool bilinear = false;

  // A mapping from points in the image to points in the complex plane.
  fractals::plane<HighPrecisionReal, DeltaReal> coords;

  // Where in the image the reference orbit is.
  // Currently always at the center of the image.
  int ref_x, ref_y;

  // See set_grid_shift()
  double shift_x = 0, shift_y = 0;

  // The calculated reference orbit, together with Taylor series terms for the
  // epsilon/dz for each iteration.
  mandelbrot::orbit_manager<LowPrecisionType, DeltaType, TermType, Terms,
                            TermPrecision1, TermPrecision2,
                            reference_orbit_type>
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
    using term_type = numbers::complex_number<0, -1000000, 1000000>;
    using high_precision_type = numbers::complex_number<Precision, 0, 0>;

    // The equations we need
    using calculation_type = mandelbrot::mandelbrot_calculation<Power>;

    // Various fudge factors. The reason these are here is to render
    // more quickly without introducing glitches, otherwise we would
    // just calculate everything to the highest precision but that would be
    // too slow.
    static constexpr int series_terms = 4;
    // These limit the Taylor series. Lower values can be a little faster, but
    // cause a lot of errors in chaotic areas, see accuracy_tests.cpp.
    static constexpr int term_precision1 = 10'000;
    static constexpr int term_precision2 = 100'000'000;
    static constexpr int num_orbits = Precision <= 1024 ? 3 : 1;

    using type = PerturbatedMandelbrotCalculation<
        low_precision_type, delta_type, term_type, high_precision_type,
        calculation_type, series_terms, term_precision1, term_precision2,
        num_orbits>;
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
    fractals::generate_fractal<mandelbrot_generator<5>>("Mandelbox (power 5)");

const fractals::fractal &mandelbrot6_fractal =
    fractals::generate_fractal<mandelbrot_generator<6>>("Mandelbrot (power 6)");

const fractals::fractal &mandelbrot7_fractal =
    fractals::generate_fractal<mandelbrot_generator<7>>("Mandelbrot (power 7)");
