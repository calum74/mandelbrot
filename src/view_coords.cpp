#include "view_coords.hpp"
#include "view_parameters.hpp"
#include "numbers/high_precision_real.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numbers>
#include <sstream>

namespace {
constexpr double degrees = std::numbers::pi / 180;

std::pair<double, double> rotate(double x, double y, double angle) {
  double c = std::cos(angle), s = std::sin(angle);
  return {x * c - y * s, x * s + y * c};
}
} // namespace

fractals::view_coords::view_coords(const value_type &x, const value_type &y,
                                   const value_type &r, int max_iterations)
    : x(x), y(y), r(r), max_iterations(max_iterations) {}

fractals::view_coords::view_coords(const view_parameters &vp) {
  std::stringstream(vp.x) >> x;
  std::stringstream(vp.y) >> y;
  std::stringstream(vp.r) >> r;
  max_iterations = vp.max_iterations;
  rotation = vp.rotation * degrees;
  depth_offset = vp.depth_offset;
}

void fractals::view_coords::write(view_parameters&vp) const {
  auto precision = get_precision();
  std::stringstream sx;
  sx << std::setprecision(precision) << x;
  vp.x = sx.str();

  std::stringstream sy;
  sy << std::setprecision(precision) << y;
  vp.y = sy.str();

  std::stringstream sr;
  sr << std::setprecision(4) << radius();
  vp.r = sr.str();

  vp.max_iterations = max_iterations;
  vp.rotation = rotation / degrees;
  vp.depth_offset = depth_offset;
}

std::pair<double, double> fractals::view_coords::display_size(int w,
                                                             int h) const {
  return {w, h * pixel_aspect};
}

const fractals::view_coords::value_type &
fractals::view_coords::min_radius() {
  static const value_type result = [] {
    value_type r;
    std::stringstream("1e-10000") >> r;
    return r;
  }();
  return result;
}

void fractals::view_coords::limit_radius() {
  if (r < min_radius())
    r = min_radius();
}

fractals::view_coords fractals::view_coords::scroll(int w, int h, int dx,
                                                    int dy) const {
  auto result = *this;
  auto [pw, ph] = display_size(w, h);
  auto size = std::min(pw, ph);
  auto [u, v] =
      rotate(2.0 * dx / size, -2.0 * dy * pixel_aspect / size, rotation);
  result.x += r * u;
  result.y += r * v;
  return result;
}

fractals::view_coords fractals::view_coords::zoom(double ratio, int w, int h,
                                                  double cx, double cy) const {
  auto C = map_point(w, h, cx, cy);
  return zoom(ratio, w, h, cx, cy, C.first, C.second);
}

fractals::view_coords fractals::view_coords::zoom(double ratio) const {
  auto c = *this;
  c.r = c.r * ratio;
  return c;
}

std::pair<fractals::view_coords::value_type, fractals::view_coords::value_type>
fractals::view_coords::map_point(int w, int h, double cx, double cy) const {
  double pw = w;
  double ph = h;

  auto pixel_width = point_size_full(w, h);

  auto [u, v] =
      rotate(cx - pw / 2, -(cy - ph / 2) * pixel_aspect, rotation);
  auto CX = x + pixel_width * u;
  auto CY = y + pixel_width * v;
  return {CX, CY};
}

fractals::view_coords fractals::view_coords::zoom(double ratio, int w, int h,
                                                  double cx, double cy,
                                                  const value_type &CX,
                                                  const value_type &CY) const {

  view_coords new_coords;
  new_coords.max_iterations = max_iterations;
  new_coords.pixel_aspect = pixel_aspect;
  new_coords.rotation = rotation;
  new_coords.depth_offset = depth_offset;
  new_coords.x = CX - (CX - x) * ratio;
  new_coords.y = CY - (CY - y) * ratio;
  new_coords.r = r * ratio;

  return new_coords;
}

fractals::view_coords
fractals::view_coords::zoom_and_rotate(double ratio, double angle, int w, int h,
                                       double cx, double cy) const {
  auto [CX, CY] = map_point(w, h, cx, cy);
  auto result = *this;
  const double u = ratio * std::cos(angle), v = ratio * std::sin(angle);
  const value_type dx = x - CX, dy = y - CY;
  result.x = CX + dx * u - dy * v;
  result.y = CY + dx * v + dy * u;
  result.r = r * ratio;
  result.rotation = std::remainder(rotation + angle, 2 * std::numbers::pi);
  return result;
}

double fractals::view_coords::point_size(int w, int h) const {
  auto [pw, ph] = display_size(w, h);
  return r.to_double() * (2.0 / std::min(pw, ph));
}

fractals::view_coords::value_type
fractals::view_coords::point_size_full(int w, int h) const {
  auto [pw, ph] = display_size(w, h);
  return r * (2.0 / std::min(pw, ph));
}

fractals::view_coords::value_type fractals::view_coords::top(int w,
                                                             int h) const {
  auto [pw, ph] = display_size(w, h);
  return pw > ph ? y + r : y + r * (ph / pw);
}

fractals::view_coords::value_type fractals::view_coords::left(int w,
                                                              int h) const {
  auto [pw, ph] = display_size(w, h);
  return pw > ph ? x - r * (pw / ph) : x - r;
}

std::ostream &fractals::operator<<(std::ostream &os,
                                   const view_coords &coords) {
  int width = coords.get_precision();

  return os << '(' << std::setprecision(width) << coords.x << ',' << coords.y
            << ',' << coords.r << ',' << coords.max_iterations << ')';
}

std::istream &fractals::operator>>(std::istream &is, view_coords &coords) {
  // !! This has no error detection and recovery whatsoever
  char ch1, ch2, ch3, ch4, ch5;
  return is >> ch1 >> coords.x >> ch2 >> coords.y >> ch3 >> coords.r >> ch4 >>
         coords.max_iterations >> ch5;
}

int fractals::view_coords::get_precision(int d) const {
  int zeros = numbers::count_fractional_zeros(r);
  return d + zeros * 0.30103;
}

numbers::radius fractals::view_coords::radius() const {
  return numbers::number_cast<numbers::radius>(r);
}

fractals::mapped_point
fractals::view_coords::map_point(int w, int h, const view_coords &p) const {

  // These can be too small for a double
  using real_type = numbers::high_exponent_double;
  auto dr = numbers::number_cast<real_type>(r);
  auto dx = (numbers::number_cast<real_type>(p.x - x) / dr).to_double();
  auto dy = (numbers::number_cast<real_type>(p.y - y) / dr).to_double();
  auto [pw, ph] = display_size(w, h);
  auto scale = std::min(pw, ph) / 2.0;

  auto [u, v] = rotate(dx, dy, -rotation);
  return {w / 2.0 + scale * u, h / 2.0 - scale * v / pixel_aspect,
          radius() / p.radius()};
}

bool fractals::view_coords::same_view(const view_coords &other) const {
  return x == other.x && y == other.y && r == other.r &&
         rotation == other.rotation;
}

