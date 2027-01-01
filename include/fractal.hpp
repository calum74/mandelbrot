// The interface for a type of fractal, such as the cubic Mandelbrot set.

#pragma once

#include <memory>
#include <string>
#include "mandelbrot_fwd.hpp"

namespace fractals {
  // These are global constants, see mandelbrot.hpp, and never change.
  class fractal {
  public:
    virtual ~fractal() = default;

    // Each view needs its own factory, because factories reuse calculations
    virtual std::shared_ptr<fractal_calculation_factory> create() const = 0;

    // The unique name, which is saved in bookmarks
    virtual std::string name() const = 0;

    // A name for a group of similar fractals
    virtual std::string family() const = 0;
  };
} // namespace fractals

