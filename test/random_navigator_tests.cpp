// Tests where random_navigator goes, using images with known contents.

#include "random_navigator.hpp"

#undef NDEBUG
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>

namespace {
using fractals::random_navigator;
using fractals::view_pixmap;

constexpr int width = 320, height = 240, seeds = 50;
constexpr float unknown = std::numeric_limits<float>::quiet_NaN();

// Calls fn(x, y) for each pixel, which returns its depth and slope
template <typename Fn> view_pixmap make_image(Fn fn) {
  view_pixmap image(width, height, {0, 0});
  for (int y = 0; y < height; ++y)
    for (int x = 0; x < width; ++x) {
      auto [depth, slope] = fn(x, y);
      image(x, y) = {depth, 0, slope, slope * 0};
    }
  return image;
}

struct pixel {
  double depth;
  float slope;
};

// A vertical filament, where the slope depends on the distance
pixel filament(int x, int center, double depth) {
  return {depth, 3.0f / (1 + std::abs(x - center))};
}

// Returns how often `fn(point)` is true for different seeds
template <typename Fn>
int count(const view_pixmap &image, double render_time, double available,
          Fn fn) {
  int result = 0;
  for (int seed = 0; seed < seeds; ++seed) {
    auto p = random_navigator(seed).next(image, render_time, available);
    assert(p);
    assert(p->x >= 0 && p->x <= width && p->y >= 0 && p->y <= height);
    result += fn(*p);
  }
  return result;
}

const auto on_left = [](random_navigator::point p) { return p.x < width / 2; };
const int left = width * 0.3, right = width * 0.7;

void test_nothing_to_see() {
  random_navigator navigator(1);
  auto empty = make_image([](int x, int) { return pixel{100 + 0.01 * x, 0.01f}; });
  assert(!navigator.next(empty, 0.1, 1));
  auto solid = make_image([](int, int) { return pixel{0, 0}; });
  assert(!navigator.next(solid, 0.1, 1));
  auto flat = make_image([](int, int) { return pixel{100, unknown}; });
  assert(!navigator.next(flat, 0.1, 1));
  assert(!navigator.next(view_pixmap(), 0.1, 1));

  // Uses whatever there is, even if it's all unsuitable
  auto noise = make_image([](int, int) { return pixel{100, 50}; });
  assert(navigator.next(noise, 0.1, 1));
  auto edge = make_image([](int x, int) {
    return x == 0 ? pixel{100, 2} : pixel{100, 0};
  });
  assert(navigator.next(edge, 0.1, 1));
}

void test_avoids_solid_and_noise() {
  auto solid = make_image([](int x, int) {
    return x < left ? pixel{0, 0}
           : x < width / 2 ? filament(x, left, 100)
                           : filament(x, right, 100);
  });
  auto noise = make_image([](int x, int) {
    return x < width * 0.45 ? pixel{100, x % 4 ? 20.0f : 2.0f}
                            : filament(x, right, 100);
  });
  const int a = count(solid, 0.1, 1, on_left), b = count(noise, 0.1, 1, on_left);
  std::cout << "Solid " << a << ", noise " << b << " of " << seeds << std::endl;
  // The first choice is quite random, so these are only unlikely. The results also
  // depend on the standard library.
  assert(a < seeds / 5);
  assert(b < seeds / 5);
}

void test_cost() {
  auto image = make_image([](int x, int) {
    return x < width / 2 ? filament(x, left, 1000) : filament(x, right, 8000);
  });
  const int slow = count(image, 10, 1, on_left), fast = count(image, 0.01, 1, on_left);
  std::cout << "Cheap when slow " << slow << ", when fast " << fast << " of "
            << seeds << std::endl;
  assert(slow == seeds);
  // Doesn't always choose the cheapest if there is enough time
  assert(fast < seeds / 2);
}

void test_random() {
  // Two places that are equally good
  auto image = make_image([](int x, int) {
    return x < width / 2 ? filament(x, left, 100) : filament(x, width - left, 100);
  });
  const int n = count(image, 0.1, 1, on_left);
  std::cout << "Left " << n << " of " << seeds << std::endl;
  assert(n > seeds / 5 && n < seeds * 4 / 5);

  random_navigator n1(7), n2(7);
  for (int i = 0; i < 10; ++i) {
    auto p1 = n1.next(image, 0.1, 1), p2 = n2.next(image, 0.1, 1);
    assert(p1->x == p2->x && p1->y == p2->y);
  }
}

void test_without_slopes() {
  // A narrow ridge, beside a solid area
  auto image = make_image([](int x, int) {
    return x < left ? pixel{0, unknown}
                    : pixel{100 + 20 / (1 + 0.1 * std::abs(x - right)), unknown};
  });
  assert(count(image, 0.1, 1, on_left) < seeds / 5);
}

// Zooming in on a point brings it gradually to the center
void test_steering() {
  double cx = 230, cy = 70; // The only interesting point
  random_navigator navigator(3);
  double distance = std::hypot(cx - width / 2.0, cy - height / 2.0);
  for (int i = 0; i < 6; ++i) {
    auto image = make_image([&](int x, int y) {
      return pixel{100, float(3 / (1 + std::hypot(x - cx, y - cy)))};
    });
    auto p = navigator.next(image, 0.1, 1);
    assert(p);
    cx = p->x + 2 * (cx - p->x);
    cy = p->y + 2 * (cy - p->y);
    const double d = std::hypot(cx - width / 2.0, cy - height / 2.0);
    assert(d < 0.8 * distance + 15); // The target is within a few pixels
    distance = d;
  }
  assert(distance < 20);
}

// Asks for a minibrot after a while, and then for one at any distance
void test_minibrot_distance() {
  auto image = make_image([](int x, int) { return filament(x, width / 2, 100); });
  for (int seed = 0; seed < 10; ++seed) {
    random_navigator navigator(seed);
    for (int journey = 0; journey < 2; ++journey) {
      int steps = 0;
      double last = 0;
      for (; navigator.minibrot_distance() == 0; ++steps)
        assert(navigator.next(image, 0.1, 1));
      assert(steps >= 3 && steps <= 20);
      assert(navigator.minibrot_distance() < 20); // Prefers a close one
      for (int i = 0; i < 20; ++i) {
        const double distance = navigator.minibrot_distance();
        assert(distance > last);
        last = distance;
        navigator.next(image, 0.1, 1);
      }
      assert(last > 1000);
      navigator.restart();
      assert(navigator.minibrot_distance() == 0);
    }
  }
}

// Prefers places that are near to a minibrot
void test_prefers_nearby_minibrots() {
  auto image = make_image([](int x, int) {
    return x < width / 2 ? filament(x, left, 100) : filament(x, width - left, 100);
  });
  for (bool near_left : {true, false})
    for (int seed = 0; seed < seeds; ++seed) {
      auto p = random_navigator(seed).next(
          image, 0.1, 1,
          [&](random_navigator::point q) -> std::optional<double> {
            if (on_left(q) == near_left)
              return 5;
            return std::nullopt; // Assumes that it's far away
          });
      assert(p && on_left(*p) == near_left);
    }
}

// A minibrot that's a very long way away isn't worse than not finding one
void test_distant_minibrots() {
  auto image = make_image([](int x, int) {
    return x < width / 2 ? filament(x, left, 100) : filament(x, width - left, 100);
  });
  for (bool known_left : {true, false})
    for (int seed = 0; seed < seeds; ++seed) {
      random_navigator with(seed), without(seed);
      auto p = with.next(image, 0.1, 1,
                         [&](random_navigator::point q) -> std::optional<double> {
                           if (on_left(q) == known_left)
                             return 500;
                           return std::nullopt;
                         });
      auto q = without.next(image, 0.1, 1);
      assert(p && q && p->x == q->x && p->y == q->y);
    }
}

void test_next_towards() {
  const view_pixmap image(width, height, {0, 0});
  random_navigator navigator(1);
  double x = 3, y = height - 2; // Nearly at the corner
  for (int i = 0; i < 20; ++i) {
    auto p = navigator.next_towards(image, {x, y});
    assert(p.x >= 0 && p.x <= width && p.y >= 0 && p.y <= height);
    x = 2 * x - p.x;
    y = 2 * y - p.y;
    assert(x >= 0 && x <= width && y >= 0 && y <= height);
  }
  assert(std::hypot(x - width / 2.0, y - height / 2.0) < 1);
}
} // namespace

int main() {
  test_nothing_to_see();
  test_avoids_solid_and_noise();
  test_cost();
  test_random();
  test_without_slopes();
  test_steering();
  test_minibrot_distance();
  test_prefers_nearby_minibrots();
  test_distant_minibrots();
  test_next_towards();
  return 0;
}
