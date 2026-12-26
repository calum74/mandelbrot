// Tests displays where the pixels aren't square

#include "plane.hpp"
#include "view_coords.hpp"

#undef NDEBUG
#include <cassert>
#include <cmath>
#include <iostream>

namespace {
using fractals::view_coords;

bool near(double a, double b) { return std::abs(a - b) < 1e-9; }

double to_double(const view_coords::value_type &x) { return x.to_double(); }

const struct {
  int w, h;
  double aspect;
} displays[] = {{800, 600, 1}, {600, 800, 1},  {80, 24, 2},  {40, 24, 2},
                {20, 24, 2},   {160, 24, 0.5}, {20, 24, 0.5}, {80, 48, 1.1}};

void test_plane() {
  for (auto &d : displays) {
    view_coords c{-0.5, 0.25, 1.5, 500};
    c.pixel_aspect = d.aspect;
    fractals::plane<double, double> p(c, d.w, d.h);

    // Pixels have the right shape
    assert(near(-p.dy / p.dx, d.aspect));

    // The radius reaches the nearest edge
    assert(near(std::min(p.w, p.h), 3.0));

    // The view is centered
    assert(near(p.x0 + p.w / 2, -0.5));
    assert(near(p.y0 - p.h / 2, 0.25));

    // Other calculations agree
    assert(near(to_double(c.left(d.w, d.h)), p.x0));
    assert(near(to_double(c.top(d.w, d.h)), p.y0));
    assert(near(c.point_size(d.w, d.h), p.dx));
    for (int x : {0, 7, d.w}) {
      for (int y : {0, 5, d.h}) {
        auto [cx, cy] = c.map_point(d.w, d.h, x, y);
        assert(near(to_double(cx), p.get_x(x)));
        assert(near(to_double(cy), p.get_y(y)));

        // The inverse
        view_coords target{cx, cy, 0.1, 500};
        auto m = c.map_point(d.w, d.h, target);
        assert(near(m.x, x));
        assert(near(m.y, y));
      }
    }
  }
}

void test_navigation() {
  for (auto &d : displays) {
    view_coords c{-0.5, 0.25, 1.5, 500};
    c.pixel_aspect = d.aspect;

    // The point under the cursor doesn't move when zooming
    auto before = c.map_point(d.w, d.h, 7, 5);
    auto zoomed = c.zoom(0.5, d.w, d.h, 7, 5);
    assert(zoomed.pixel_aspect == d.aspect);
    auto after = zoomed.map_point(d.w, d.h, 7, 5);
    assert(near(to_double(before.first), to_double(after.first)));
    assert(near(to_double(before.second), to_double(after.second)));

    // Scrolling moves the image by a number of pixels
    auto scrolled = c.scroll(d.w, d.h, 3, -2);
    assert(scrolled.pixel_aspect == d.aspect);
    auto moved = scrolled.map_point(d.w, d.h, 4, 7);
    assert(near(to_double(before.first), to_double(moved.first)));
    assert(near(to_double(before.second), to_double(moved.second)));
  }
}
} // namespace

int main() {
  test_plane();
  test_navigation();
  std::cout << "Aspect tests passed\n";
}
