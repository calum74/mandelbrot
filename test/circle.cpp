/*
  Sample showing how to add new fractals. The tests also use it as a fractal that
  isn't z -> z^n + c.
*/

#include "make_fractal.hpp"

// Define a new fractal by inheriting from fractals::fractal_calculation
// In this case we'll specify the data-type of real numbers as a template
// parameter.
template <typename Real> class Circle : public fractals::fractal_calculation {
public:
  // Your coordinate system for this fractal.
  // Real specifies how you're going to store your coordinates.
  fractals::plane<Real> coords;

  void initialize(const view_coords &c, int w, int h,
                  std::atomic<bool> &stop) override {
    coords = {c, w, h};
  }

  // Returns whether these types are precise enough for these coordinates.
  // Otherwise, the next type in the list is tried.
  static bool valid_for(const view_coords &c) {
    return numbers::valid_precision(numbers::number_cast<Real>(c.r));
  }

  static view_coords initial_coords() { return {0, 0, 1.5, 2}; }

  double calculate(int x, int y) const override {
    auto point = coords(x, y);

    return point.x * point.x + point.y * point.y >= 1.0;
  }
};

const fractals::fractal &circle_fractal =
    fractals::make_fractal<Circle<double>,
                           Circle<numbers::high_precision_real<1024>>>("Circle");
