// Finds pixels that have the same value as each other, see doc/symmetry.md.

#pragma once
#include <atomic>
#include <cstdint>
#include <optional>
#include <vector>

namespace fractals {
class fractal_calculation;

/*
  The pixels in a view that have the same value, because the view is
  (approximately) unchanged when it's rotated around a point by a half or a
  quarter turn.

  Other rotations are possible, but they don't map pixels onto pixels.
*/
class pixel_symmetry {
public:
  // Rotates a vector (x,y) to (cos*x - sin*y, sin*x + cos*y)
  struct rotation {
    int cos, sin;
  };

  // How far to move the pixel grid, in pixels, so that the center of rotation is
  // on a pixel or on the corner of a pixel.
  struct grid_shift {
    double x = 0, y = 0;
  };

  /*
    Finds which parts of a view are symmetrical.

    (center_x, center_y) is the center of rotation in pixels. It doesn't need to
    be inside the view.
    power is the power of the fractal, z -> z^power + c.
    pixel_aspect is the height of a pixel divided by its width.
    If `shift` is given, then the grid can't be moved, for example because some
    pixels have been calculated already.

    Returns nullopt if there isn't a symmetry.
  */
  static std::optional<pixel_symmetry>
  find(const fractal_calculation &calculation, int w, int h, double center_x,
       double center_y, int power, double pixel_aspect,
       std::optional<grid_shift> shift, int threads, std::atomic<bool> &stop);

  // Whether a fractal can have a symmetry that maps pixels onto pixels
  static bool possible(int power) { return power > 0 && power % 2 == 0; }

  grid_shift shift() const { return offset; }

  // The proportion of pixels that don't need to be calculated
  double saving() const;

  // How many rotations leave (x,y) unchanged: 1, 2 or 4.
  int order(int x, int y) const;

  // Calls fn(x2, y2, turn) for each other pixel in the view that has the same
  // value as (x,y). `turn` is the rotation from (x,y) to (x2,y2), which also
  // rotates its slope.
  template <typename Fn> void for_each_copy(int x, int y, Fn fn) const {
    int n = order(x, y);
    if (n >= 2)
      call_if_visible(center_x2 - x, center_y2 - y, half_turn, fn);
    if (n == 4) {
      int a = (center_x2 + center_y2) / 2, b = (center_y2 - center_x2) / 2;
      call_if_visible(a - y, b + x, quarter_turn, fn);
      call_if_visible(y - b, a - x, three_quarter_turn, fn);
    }
  }

private:
  static constexpr rotation quarter_turn{0, 1}, half_turn{-1, 0},
      three_quarter_turn{0, -1};

  pixel_symmetry() = default;

  template <typename Fn>
  void call_if_visible(int x, int y, const rotation &turn, Fn &fn) const {
    if (x >= 0 && x < width && y >= 0 && y < height)
      fn(x, y, turn);
  }

  double distance_squared(double x, double y) const;

  int width = 0, height = 0;
  double aspect = 1;
  grid_shift offset;

  // Twice the coordinates of the center, so that they are integers
  int center_x2 = 0, center_y2 = 0;

  // The view is divided into rings around the center
  struct ring {
    double outer_radius_squared;
    int order;
  };
  std::vector<ring> rings;
};
} // namespace fractals
