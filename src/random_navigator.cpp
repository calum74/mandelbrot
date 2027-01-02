// Implements random_navigator.

#include "random_navigator.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {
using point = fractals::random_navigator::point;

// The slope is roughly 3 divided by the distance in pixels to the boundary of the
// set, see calculation_pixmap.cpp
constexpr double min_target_slope = 0.5, max_target_slope = 4;
constexpr double boundary_slope = 1; // The boundary is about 3 pixels away
constexpr int reference_size = 640;  // Of an image in pixels, for boundary_slope
constexpr double noise_slope = 3;    // The boundary is closer than a pixel

// How much deeper each image should be than the last. Without this, the cheapest
// places are always the best, and they all look like plain filaments.
constexpr double depth_growth = 1.25;

constexpr int max_candidates = 150;

// How many zooms there are between minibrots. They get further apart as we zoom in, but
// are close together again next to a minibrot, so don't leave it too long.
constexpr int min_steps = 5, max_steps = 9;

constexpr int nearby_distance = 6; // This is as good as anything closer
constexpr double distance_penalty = 1.0;

// How many zooms it can take to get to a minibrot. Look for a close one first, but
// there might not be any in deep views, so soon accept one at any distance. A long
// dive to one point is better than never arriving.
constexpr double initial_distance = 10, distance_growth = 1.5;

// Assume that minibrots that we can't find are at least this far away
constexpr double unknown_distance = 80;

bool is_solid(const fractals::error_value<double> &p) { return p.value == 0; }

// How much the depth changes between pixels
double get_slope(const fractals::view_pixmap &image, int x, int y) {
  const auto &p = image(x, y);
  if (!std::isnan(p.dx))
    return std::hypot(p.dx, p.dy);
  // The fractal doesn't calculate slopes
  const auto &px = image(x + 1 < image.width() ? x + 1 : std::max(x - 1, 0), y);
  const auto &py = image(x, y + 1 < image.height() ? y + 1 : std::max(y - 1, 0));
  if (is_solid(px) || is_solid(py))
    return noise_slope;
  return std::hypot(px.value - p.value, py.value - p.value);
}

// What's in part of an image. The proportions are between 0 and 1.
struct contents {
  double pixels = 0, solid = 0, noise = 0, boundary = 0;
  double depth = 0; // The total of the pixels that aren't solid

  contents &operator+=(const contents &c) {
    pixels += c.pixels;
    solid += c.solid;
    noise += c.noise;
    boundary += c.boundary;
    depth += c.depth;
    return *this;
  }
  double average_depth() const {
    return pixels > solid ? depth / (pixels - solid) : 0;
  }
};

// Quickly finds the contents of any rectangle, by dividing the image into blocks
class block_totals {
public:
  explicit block_totals(const fractals::view_pixmap &image)
      : size(std::max(1, std::min(image.width(), image.height()) / 64)),
        w((image.width() + size - 1) / size),
        h((image.height() + size - 1) / size), blocks(w * h) {}

  contents &block_at(int x, int y) { return blocks[x / size + y / size * w]; }

  // Rounded to whole blocks. Always contains at least one.
  contents get(double x0, double y0, double x1, double y1) const {
    const int i0 = std::clamp(int(x0 / size), 0, w - 1);
    const int j0 = std::clamp(int(y0 / size), 0, h - 1);
    const int i1 = std::clamp(int(std::ceil(x1 / size)), i0 + 1, w);
    const int j1 = std::clamp(int(std::ceil(y1 / size)), j0 + 1, h);
    contents result;
    for (int j = j0; j < j1; ++j)
      for (int i = i0; i < i1; ++i)
        result += blocks[i + j * w];
    return result;
  }

private:
  int size, w, h;
  std::vector<contents> blocks;
};

// Higher is better, and 0 is ideal. The numbers were chosen by experiment.
double get_score(const contents &c, double preferred_depth) {
  const double solid = c.solid / c.pixels, noise = c.noise / c.pixels,
               boundary = c.boundary / c.pixels;
  double score = -15 * std::max(0.0, solid - 0.3) -
                 30 * std::max(0.0, noise - 0.25) -
                 20 * std::max(0.0, 0.2 - boundary);
  const double depth = c.average_depth();
  if (depth > 0 && preferred_depth > 0) {
    const double excess = std::log2(depth / preferred_depth);
    // It's worse to be too slow than too plain
    score -= excess > 0 ? 2 * excess : -excess;
  }
  return score;
}

// To move a target towards the center, the fixed point of the zoom must be on the
// other side of it. This halves the distance with each zoom, so that the direction
// changes gradually. The limit means that we never see outside of the image, and that
// targets near the edge don't leave it.
double steer(double target, double size) {
  return std::clamp(size / 2 + 1.5 * (target - size / 2), 0.0, size);
}
} // namespace

fractals::random_navigator::random_navigator(unsigned seed) : random(seed) {
  restart();
}

void fractals::random_navigator::restart() {
  previous_target.reset();
  preferred_depth = 0;
  steps_until_minibrot =
      std::uniform_int_distribution<int>(min_steps, max_steps)(random);
}

double fractals::random_navigator::minibrot_distance() const {
  return steps_until_minibrot > 0
             ? 0
             : initial_distance * std::pow(distance_growth, -steps_until_minibrot);
}

point fractals::random_navigator::next_towards(const view_pixmap &image,
                                               point target) {
  return {steer(target.x, image.width()), steer(target.y, image.height())};
}

std::optional<point>
fractals::random_navigator::next(const view_pixmap &image, double render_time,
                                 double available_time,
                                 const std::function<std::optional<double>(point)>
                                     &distance_at) {
  const int w = image.width(), h = image.height();
  if (w < 2 || h < 2)
    return std::nullopt;

  // Use the best kind of candidate that there is
  enum { good, noisy, near_edge, kinds };
  std::vector<int> candidates[kinds];
  block_totals totals(image);
  // So that larger images of the same place have the same amount of boundary
  const double near_boundary =
      boundary_slope * std::min(1.0, double(reference_size) / std::min(w, h));
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      const auto &p = image(x, y);
      auto &block = totals.block_at(x, y);
      ++block.pixels;
      if (is_solid(p)) {
        ++block.solid;
        continue;
      }
      const double slope = get_slope(image, x, y);
      block.depth += p.value;
      block.noise += slope > noise_slope;
      block.boundary += slope > near_boundary;
      if (!(slope >= min_target_slope))
        continue;
      const bool edge = std::abs(x - w / 2.0) > 0.38 * w ||
                        std::abs(y - h / 2.0) > 0.38 * h;
      candidates[edge                       ? near_edge
                 : slope > max_target_slope ? noisy
                                            : good]
          .push_back(x + y * w);
    }

  const auto *pixels = std::find_if(std::begin(candidates), std::end(candidates),
                                    [](auto &c) { return !c.empty(); });
  if (pixels == std::end(candidates))
    return std::nullopt;

  const double depth = totals.get(0, 0, w, h).average_depth();
  preferred_depth =
      depth_growth *
      (preferred_depth == 0
           ? depth
           : std::clamp(preferred_depth, 0.5 * depth, 2 * depth));
  // The time is roughly proportional to the depth within a small part of a fractal.
  // Measuring it takes account of the computer, and of iterations that are skipped.
  if (render_time > 0)
    preferred_depth =
        std::min(preferred_depth, depth * available_time / render_time);

  struct candidate {
    point target;
    double score;
  };
  std::vector<candidate> choices;
  std::uniform_int_distribution<std::size_t> any(0, pixels->size() - 1);
  // The first choice decides what the whole journey looks like, so vary that more
  std::extreme_value_distribution<double> noise(0, previous_target ? 0.5 : 2);
  for (int i = 0; i < max_candidates; ++i) {
    const int pixel = (*pixels)[any(random)];
    const double x = pixel % w, y = pixel / w;

    // The next image, and then what we would see if we carried on to the target
    const double x0 = steer(x, w) / 2, y0 = steer(y, h) / 2;
    double score =
        get_score(totals.get(x0, y0, x0 + w / 2.0, y0 + h / 2.0),
                  preferred_depth) +
        get_score(totals.get(x - w / 8.0, y - h / 8.0, x + w / 8.0, y + h / 8.0),
                  preferred_depth);

    // Avoid sudden changes of direction
    score -= 1.5 * std::hypot(2 * x / w - 1, 2 * y / h - 1);
    if (previous_target)
      score -= 6 * std::hypot(x - previous_target->x, y - previous_target->y) / h;

    score += noise(random);
    choices.push_back({{x, y}, score});
  }

  // Measure the best ones first, because there might not be enough time for the rest
  std::sort(choices.begin(), choices.end(),
            [](const auto &a, const auto &b) { return a.score > b.score; });
  if (distance_at) {
    std::vector<std::optional<double>> distances;
    double furthest = unknown_distance;
    for (const auto &c : choices) {
      distances.push_back(distance_at(c.target));
      furthest = std::max(furthest, distances.back().value_or(0));
    }
    for (std::size_t i = 0; i < choices.size(); ++i)
      choices[i].score -=
          distance_penalty *
          std::max(0.0, distances[i].value_or(furthest) - nearby_distance);
  }
  const point best_target =
      std::max_element(choices.begin(), choices.end(),
                       [](const auto &a, const auto &b) {
                         return a.score < b.score;
                       })
          ->target;

  --steps_until_minibrot;
  const point fixed{steer(best_target.x, w), steer(best_target.y, h)};
  previous_target = {2 * best_target.x - fixed.x, 2 * best_target.y - fixed.y};
  return fixed;
}
