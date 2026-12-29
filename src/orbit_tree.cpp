// Mandelbrot sets calculated using an orbit tree. See doc/orbit_tree.md.

#include "orbit_tree.hpp"
#include "generate_fractal.hpp"
#include "mandelbrot.hpp"
#include "orbit_tree_fractal.hpp"

#include <optional>
#include <type_traits>

namespace {
fractals::orbit_tree_settings settings;

/*
  Unlike other calculations, this isn't pointwise: initialize() calculates the
  entire image using all cores, and calculate() just looks up the result. Ignores
  the grid shift.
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
    return c.r <= 2 &&
           numbers::valid_precision(number_cast<HighPrecisionReal>(c.r));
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
    const double cos = numbers::number_cast<double>(plane.cos),
                 sin = numbers::number_cast<double>(plane.sin);
    const std::complex<double> column{cos, sin},
        row = numbers::number_cast<double>(plane.dy / plane.dx) *
              std::complex<double>{-sin, cos};

    const mandelbrot::orbit_tree<LowPrecisionType, DeltaType, Terms,
                                 reference_type>
        tree(reference, plane, plane.pw / 2, plane.ph / 2, max_iterations,
             settings.options);
    // The same formulae as mandelbrot.cpp
    statistics = tree.calculate(
        1 << 16, stop,
        [&](int x, int y, const auto &z, const auto &derivative) {
          const double zn = std::log2(numbers::norm(*z));
          const double log_z = 0.5 * zn * std::log(2.0);
          const auto w =
              numbers::number_cast<std::complex<double>>(derivative) / *z;
          const double scale = -1.0 / (log_z * std::log(double(power)));
          auto &result = values[std::size_t(y) * width + x];
          result.value =
              z.iteration() + 1 - std::log2(zn) / std::log2(double(power));
          const float dx = float(scale * (w * column).real()),
                      dy = float(scale * (w * row).real());
          if (std::isfinite(dx) && std::isfinite(dy)) {
            result.dx = dx;
            result.dy = dy;
          }
        });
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
