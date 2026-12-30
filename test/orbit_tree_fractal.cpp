// Mandelbrot sets that always use an orbit tree, with adjustable parameters. This
// is only for experiments and benchmarks: the usual calculation in mandelbrot.cpp
// also has calculate_tiles(). See doc/orbit_tree.md.

#include "orbit_tree.hpp"
#include "generate_fractal.hpp"
#include "mandelbrot.hpp"
#include "orbit_tree_fractal.hpp"

#include <functional>
#include <optional>
#include <type_traits>

namespace {
fractals::orbit_tree_settings settings;

/*
  initialize() calculates the entire image using all cores, and calculate() just
  looks up the result. Ignores the grid shift.
*/
template <numbers::complex LowPrecisionType, numbers::complex DeltaType,
          numbers::complex HighPrecisionType,
          mandelbrot::Calculation Calculation>
class orbit_tree_calculation : public fractals::fractal_calculation {
  using HighPrecisionReal = typename HighPrecisionType::value_type;
  using DeltaReal = typename DeltaType::value_type;
  using reference_type =
      mandelbrot::stored_bilinear_orbit<
          LowPrecisionType,
          mandelbrot::basic_orbit<HighPrecisionType, Calculation>>;

public:
  static constexpr int power = Calculation::order;

  void initialize(const view_coords &c, int w, int h,
                  std::atomic<bool> &stop) override {
    width = w;
    values.assign(std::size_t(w) * h, {0, 0, 0});
    statistics = {};

    const fractals::plane<HighPrecisionReal, DeltaReal> plane(c, w, h);
    auto center = plane(w / 2, h / 2);
    const reference_type reference({HighPrecisionType{center.x, center.y}},
                                   c.max_iterations, stop);
    if (stop)
      return;

    switch (settings.terms) {
    case 4:
      return calculate_image<4>(reference, plane, c.max_iterations, stop);
    case 8:
      return calculate_image<8>(reference, plane, c.max_iterations, stop);
    case 12:
      return calculate_image<12>(reference, plane, c.max_iterations, stop);
    case 24:
      return calculate_image<24>(reference, plane, c.max_iterations, stop);
    default:
      return calculate_image<16>(reference, plane, c.max_iterations, stop);
    }
  }

  static bool valid_for(const view_coords &c) {
    return numbers::valid_precision(number_cast<HighPrecisionReal>(c.r));
  }

  static view_coords initial_coords() {
    return {power > 2 ? 0.0 : -0.5, 0.0, 2, 500};
  }

  double calculate(int x, int y) const override {
    return calculate_slope(x, y).value;
  }

  fractals::sloping_value calculate_slope(int x, int y) const override {
    return values[std::size_t(y) * width + x];
  }

  double average_iterations() const override {
    return double(statistics.total_iterations) / values.size();
  }

  double average_skipped() const override {
    return double(statistics.shared_iterations) / values.size();
  }

private:
  int width = 0;
  std::vector<fractals::sloping_value> values;
  mandelbrot::orbit_tree_statistics statistics;

  template <int Terms>
  void calculate_image(
      const reference_type &reference,
      const fractals::plane<HighPrecisionReal, DeltaReal> &plane,
      int max_iterations, std::atomic<bool> &stop) {
    const mandelbrot::orbit_tree<LowPrecisionType, DeltaType, Terms,
                                 typename reference_type::values_type>
        tree(reference, plane, plane.pw / 2, plane.ph / 2, DeltaType{},
             max_iterations, settings.options);
    const std::vector<char> needed(values.size(), 1);
    // Not a lambda, because calculate() would be compiled for each precision
    const std::function<void(std::span<const fractals::calculated_point>)> fn =
        [&](std::span<const fractals::calculated_point> points) {
          for (auto &p : points)
            values[std::size_t(p.y) * width + p.x] = p.value;
        };
    statistics = tree.calculate(1 << 16, needed, stop, fn);
    settings.statistics = statistics;
  }
};

template <int Power> struct generator {
  template <int Precision> struct precision {
    using type = orbit_tree_calculation<
        numbers::complex_number<48, 0, 0>,
        numbers::complex_number<48, -2 * Precision, 0>,
        numbers::complex_number<Precision, 0, 0>,
        mandelbrot::mandelbrot_calculation<Power>>;
  };
};

template <int Power> const fractals::fractal &make() {
  static const auto fractal =
      fractals::generate_fractal<generator<Power>>("Orbit tree");
  return fractal;
}
} // namespace

fractals::orbit_tree_settings &fractals::get_orbit_tree_settings() {
  return settings;
}

const fractals::fractal *fractals::orbit_tree_fractal(int power) {
  switch (power) {
  case 2:
    return &make<2>();
  case 3:
    return &make<3>();
  case 6:
    return &make<6>();
  case 7:
    return &make<7>();
  default:
    return nullptr;
  }
}
