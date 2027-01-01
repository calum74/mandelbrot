// Maps pixels to points in the fractal.

#pragma once
#include "view_coords.hpp"
#include "numbers/number_cast.hpp"

#include <cmath>
#include <optional>

namespace fractals {

template <typename T, typename Tag = void> struct point {
  T x, y;
};

// A plane maps points in the display to points in the fractal.
// The imaginary axis points up, but display rows are numbered downwards, so dy is
// negative. The display can also be rotated, see `view_coords::rotation`.
//
// C1 is the type of positions, and C2 is the type of distances, which can be less
// precise but need a larger range of exponents.
template <typename C1, typename C2> class plane {
  public:
  // The position of the top left corner of the display
  C1 x0, y0;

  // The size of the display and of its pixels, along the edges of the display
  C2 w, h, dx, dy;
  int pw, ph; // In pixels

  // The cosine and sine of the rotation
  C2 cos, sin;

  plane() = default;

  plane(const view_coords &c, int pw, int ph)
      : pw(pw), ph(ph), cos(std::cos(c.rotation)), sin(std::sin(c.rotation)) {
    auto [display_w, display_h] = c.display_size(pw, ph);
    if (display_w > display_h) {
      h = number_cast<C2>(c.r) * C2(2);
      w = number_cast<C2>(c.r) * C2((2.0 * display_w) / display_h);
    } else {
      w = number_cast<C2>(c.r) * C2(2);
      h = number_cast<C2>(c.r) * C2((2.0 * display_h) / display_w);
    }
    dx = w * C2(1.0 / pw);
    dy = h * C2(-1.0 / ph);

    auto corner = rotate(w * C2(-0.5), h * C2(0.5));
    x0 = number_cast<C1>(c.x) + numbers::number_cast<C1>(corner.x);
    y0 = number_cast<C1>(c.y) + numbers::number_cast<C1>(corner.y);
  }

  // Gets the distance in the fractal between points that are (x,y) pixels apart
  point<C2> get_delta(double x, double y) const {
    return rotate(dx * C2(x), dy * C2(y));
  }

  // Gets the point in the fractal at the pixel (x,y)
  point<C1> operator()(int x, int y) const {
    auto d = get_delta(x, y);
    return {x0 + numbers::number_cast<C1>(d.x),
            y0 + numbers::number_cast<C1>(d.y)};
  }

  // Gets the size of a rectangle, aligned to the axes of the fractal, that
  // contains the whole display. This is larger than (w,h) if it's rotated.
  point<C2> bounds() const {
    auto abs = [](const C2 &x) { return x < C2(0) ? C2(0) - x : x; };
    return {abs(cos) * w + abs(sin) * h, abs(sin) * w + abs(cos) * h};
  }

  // Finds the pixel containing a point in the fractal, if it's in the display
  std::optional<point<int>> to_pixel(const C1 &x, const C1 &y) const {
    auto u = numbers::number_cast<C2>(x - x0);
    auto v = numbers::number_cast<C2>(y - y0);
    double px = numbers::number_cast<double>((u * cos + v * sin) / dx);
    double py = numbers::number_cast<double>((v * cos - u * sin) / dy);
    if (px >= 0 && px < pw && py >= 0 && py < ph)
      return point<int>{int(px), int(py)};
    return std::nullopt;
  }

private:
  point<C2> rotate(const C2 &x, const C2 &y) const {
    return {x * cos - y * sin, x * sin + y * cos};
  }
};
} // namespace fractals
