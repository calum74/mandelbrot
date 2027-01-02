// Tests finding the center of rotational symmetry.

#include "../src/mandelbrot_reference.hpp"
#include "circle.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "rotational_center.hpp"
#include "view_animation.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numbers>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

using namespace std::literals::chrono_literals;

namespace {
struct example {
  const char *name;
  int power;
  const char *x, *y, *r;
  int iterations;
  bool smooth; // False if the image is too noisy (or slow) to compare pixels
};

const example examples[] = {
    {"Hairball", 2,
     "-1.40457941630922535178",
     "-0.00066024881388888169",
     "7.126e-18", 3259, false},
    {"Myosis 2", 2,
     "-1.7685349126552966812766707704232787739755234828804185844454478507",
     "0.0032386122989633924064054922316886604894171641045772280014581968",
     "3.02e-61", 4038, true},
    {"Deep e-244", 2,
     "-1.2451431313296965992595446242064765773295754197465072389705916248629595725756506891152487625917620241992704567699605776972700720138693983162135603197819248174794915307069717563617608527072850727084160761802505748186902656864199002539617945659707437",
     "0.1129464004197518541367550032226550694977975346933988199521598713058541973777668228286532272837734048322153526980300455893618060035258134054618777734585815998551253164356648501435374955980721073644058570062329246582145844800427365081863202251125455",
     "5.375e-244", 153320, false},
    {"Cubic Julia 1", 3,
     "-0.4895780267594967411523323667937297908695973155355668003875",
     "0.6070244724540676875298437063159749608225132781730385594912",
     "9.424e-56", 84514, true},
};

fractals::view_coords get_coords(const example &e) {
  fractals::view_parameters params;
  params.x = e.x;
  params.y = e.y;
  params.r = e.r;
  params.max_iterations = e.iterations;
  return params;
}

std::optional<fractals::view_coords> find(const fractals::view_coords &c,
                                          int power) {
  std::atomic<bool> stop = false;
  return fractals::find_rotational_center(c, power, stop);
}

// The distance between two views, relative to the radius of a
double distance(const fractals::view_coords &a,
                const fractals::view_coords &b) {
  using real = numbers::high_exponent_double;
  auto r = numbers::number_cast<real>(a.r);
  return std::hypot(
      (numbers::number_cast<real>(b.x - a.x) / r).to_double(),
      (numbers::number_cast<real>(b.y - a.y) / r).to_double());
}

// Measures how different the image is when it's rotated around its center,
// relative to the variation in the image.
double asymmetry(const fractals::view_coords &c, int power, int order) {
  constexpr int size = 201;
  std::atomic<bool> stop = false;
  auto factory = (power == 3 ? mandelbrot3_fractal : mandelbrot_fractal).create();
  auto calculation = factory->create(c, size, size, stop);

  double difference = 0, variation = 0;
  auto depth = [&](double angle) {
    // Depth is very noisy, so measure the average over a small area
    double total = 0;
    int cx = std::lround(size / 2 + 40 * std::cos(angle));
    int cy = std::lround(size / 2 + 40 * std::sin(angle));
    for (int j = -3; j <= 3; ++j)
      for (int i = -3; i <= 3; ++i)
        total += calculation->calculate(cx + i, cy + j);
    return total / 49;
  };
  constexpr int steps = 48;
  std::vector<double> depths, rotated;
  double mean = 0;
  for (int i = 0; i < steps; ++i) {
    double angle = 2 * std::numbers::pi * i / steps;
    depths.push_back(depth(angle));
    rotated.push_back(depth(angle + 2 * std::numbers::pi / order));
    mean += depths.back() / steps;
  }
  for (int i = 0; i < steps; ++i) {
    difference += std::abs(depths[i] - rotated[i]);
    variation += std::abs(depths[i] - mean);
  }
  return difference / variation;
}

void test_examples() {
  for (auto &e : examples) {
    auto coords = get_coords(e);
    auto center = find(coords, e.power);
    assert(center);
    assert(center->r == coords.r);
    assert(center->max_iterations == coords.max_iterations);
    assert(distance(coords, *center) < 1);

    std::cout << e.name << ": moved " << distance(coords, *center);
    if (e.smooth) {
      // The image really is symmetrical around the center, for the right order
      auto zoomed = center->zoom(0.5);
      double symmetry = asymmetry(zoomed, e.power, e.power);
      double wrong_order = asymmetry(zoomed, e.power, e.power == 3 ? 2 : 3);
      std::cout << ", asymmetry " << symmetry << " (wrong order " << wrong_order
                << ")";
      assert(symmetry < 0.5 * wrong_order);
    }
    std::cout << std::endl;

    // Finds the same place when starting from there or from somewhere else
    auto again = find(*center, e.power);
    assert(again && distance(*center, *again) < 1e-6);
    auto moved = coords;
    moved.x += moved.r * 0.2;
    moved.y -= moved.r * 0.1;
    again = find(moved, e.power);
    assert(again && distance(*center, *again) < 1e-6);
  }
}

void test_not_found() {
  assert(!find({-0.5, 0.0, 2.0, 500}, 2));  // Initial view
  assert(!find({0.0, 0.0, 2.0, 500}, 3));   // Initial cubic view
  assert(!find({1.0, 1.0, 0.1, 500}, 2));   // Outside the set
  assert(!find({0.05, 0.05, 0.01, 500}, 2)); // Inside the set

  auto coords = get_coords(examples[0]);
  assert(!find(coords, 0)); // Unsupported fractals
  assert(!find(coords, 8));

  std::atomic<bool> stop = true;
  assert(!fractals::find_rotational_center(coords, 2, stop));
}

class test_listener : public fractals::view_listener {
public:
  std::atomic<bool> animation_done = false;
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void calculation_finished(const fractals::calculation_metrics &) override {}
  void animation_finished(const fractals::calculation_metrics &) override {
    animation_done = true;
  }
};

// Tests the command used by the application
void test_view() {
  test_listener listener;
  fractals::view_animation view(listener);
  view.set_size(64, 32);
  view.set_fractal(mandelbrot_fractal, true, false);

  assert(view.get_fractal_power() == 2);
  view.set_fractal(circle_fractal, true, false);
  assert(view.get_fractal_power() == 0);
  view.set_fractal(mandelbrot_fractal, true, false);

  auto coords = get_coords(examples[0]);
  auto center = find(coords, 2);

  // Nothing happens if the view has changed since looking for the center
  for (auto moved : {coords.zoom(0.5), coords.scroll(64, 32, 1, 0),
                     coords.scroll(64, 32, 0, 1)}) {
    view.set_coords(moved, false);
    assert(!view.zoom_to(coords, *center));
    assert(!view.is_animating());
    auto &c = view.get_coords();
    assert(c.x == moved.x && c.y == moved.y && c.r == moved.r);
  }

  view.set_coords(coords, false);
  fractals::view_coords from;
  assert(view.copy_coords(from, false));
  assert(view.zoom_to(from, *center));
  auto deadline = std::chrono::steady_clock::now() + 20s;
  while (!listener.animation_done) {
    assert(std::chrono::steady_clock::now() < deadline);
    std::this_thread::sleep_for(5ms);
  }
  assert(view.get_coords().x == center->x);
  assert(view.get_coords().y == center->y);
  assert(view.get_coords().r == coords.r * 0.5);
}

// Coordinates are mapped to pixels, even when they are too small for a double
void test_map_point() {
  auto a = get_coords(examples[2]);
  a.r = a.r * 1e-100;
  auto b = a;
  b.x += a.r * 0.5;
  b.y += a.r * 0.25;
  auto p = a.map_point(200, 100, b);
  assert(std::abs(p.x - 125) < 1e-6 && std::abs(p.y - 37.5) < 1e-6);
}
} // namespace

void test_find_minibrot() {
  std::atomic<bool> stop = false;
  // The largest minibrot on the real axis, where c^3 + 2c^2 + c + 1 = 0
  const fractals::view_coords antenna{-1.75, 0.01, 0.2, 1000};
  auto m = fractals::find_minibrot(antenna, 2, 0.5, stop);
  assert(m && m->period == 3);
  const double size = m->size.to_double();
  std::cout << "Period 3: size " << size << std::endl;
  assert(size > 0.017 && size < 0.021);
  auto expected = antenna;
  expected.x = -1.7548776662466927 - size / 2;
  expected.y = 0;
  assert(distance(m->coords, expected) < 1e-3);

  // Ignores large minibrots
  m = fractals::find_minibrot(antenna, 2, 0.01, stop);
  assert(!m || m->size.to_double() <= 0.01 * 0.2 * 1.0001);
  assert(!fractals::find_minibrot(antenna, 0, 0.5, stop)); // Unsupported fractals
  stop = true;
  assert(!fractals::find_minibrot(antenna, 2, 0.5, stop));
  stop = false;

  for (auto &e : examples) {
    if (e.iterations > 100000)
      continue; // Slow
    auto found = fractals::find_minibrot(get_coords(e), e.power, 0.5, stop);
    assert(found);
    const int period = found->period;
    // Zoom in on it, and find it again before the position becomes inaccurate
    auto coords = found->coords;
    int zooms = 0;
    for (; (coords.radius() / found->size).to_double() > 3; ++zooms) {
      coords = coords.zoom(0.5);
      if (zooms % 15 == 14) {
        auto again = fractals::find_minibrot(coords, e.power, 0.5, stop);
        if (again && again->period == period) {
          assert(distance(coords, again->coords) < 0.01);
          coords = again->coords;
        }
      }
    }
    // Now we can see all of it
    coords.max_iterations = 20 * period;
    constexpr int pixels = 41;
    auto calculation = (e.power == 3 ? mandelbrot3_fractal : mandelbrot_fractal)
                           .create()
                           ->create(coords, pixels, pixels, stop);
    int solid = 0, solid_edge = 0;
    for (int y = 0; y < pixels; ++y)
      for (int x = 0; x < pixels; ++x)
        if (calculation->calculate(x, y) == 0) {
          ++solid;
          solid_edge += x == 0 || y == 0 || x == pixels - 1 || y == pixels - 1;
        }
    std::cout << e.name << ": minibrot of period " << period << " after " << zooms
              << " zooms, solid pixels " << solid << std::endl;
    assert(calculation->calculate(pixels / 2, pixels / 2) == 0);
    assert(solid > 0.03 * pixels * pixels && solid < 0.5 * pixels * pixels);
    assert(solid_edge == 0);
  }
}

// Orbits that escape can look like tiny minibrots that don't exist
void test_no_false_minibrots() {
  std::atomic<bool> stop = false;
  int probes = 0;
  for (double x : {-0.77, -0.75, -0.73}) {
    // Zoom in until a minibrot is visible, and look at its surroundings
    auto m = fractals::find_minibrot({x, 0.1, 0.02, 20000}, 2, 1 / 16.0, stop);
    for (int level = 0; level < 2 && m; ++level) {
      auto coords = m->coords;
      while ((coords.radius() / m->size).to_double() > 3)
        coords = coords.zoom(0.5);
      coords.max_iterations = 20000;
      std::optional<fractals::minibrot> next;
      for (int i = 0; i < 100; ++i) {
        auto place = coords;
        std::tie(place.x, place.y) =
            coords.map_point(10, 10, i % 10 + 0.5, i / 10 + 0.5);
        place.r = coords.r * 0.25;
        auto found = fractals::find_minibrot(place, 2, 1 / 16.0, stop);
        if (!found)
          continue;
        ++probes;
        assert(found->size.ln_r() > -1000);
        if (!next)
          next = found;
      }
      m = next;
    }
  }
  std::cout << "Sensible sizes of " << probes << " minibrots\n";
  assert(probes > 100);
}

using reference_ptr = std::shared_ptr<const fractals::reference_orbit>;

// A copy of a reference with the wrong position, to find out whether it's used. If so,
// then the results move by `shift`, which is relative to the radius.
template <int N>
reference_ptr make_wrong(const reference_ptr &reference, double shift) {
  using type = fractals::mandelbrot_reference_orbit<N>;
  auto &r = dynamic_cast<const type &>(*reference);
  auto position = r.position;
  position += typename type::delta_type{
      numbers::number_cast<typename type::real_type>(r.coords.r) *
          typename type::real_type(shift),
      typename type::real_type(0)};
  return std::make_shared<type>(r.coords, r.values, position, r.radius,
                                r.complete);
}

reference_ptr make_wrong(const reference_ptr &reference, double shift) {
  return reference->power == 3 ? make_wrong<3>(reference, shift)
                               : make_wrong<2>(reference, shift);
}

bool is_complete(const reference_ptr &reference) {
  if (reference->power == 3)
    return dynamic_cast<const fractals::mandelbrot_reference_orbit<3> &>(
               *reference).complete;
  return dynamic_cast<const fractals::mandelbrot_reference_orbit<2> &>(
             *reference).complete;
}

// Searching with a reference gives the same results as without one. Returns whether
// each function found something.
std::pair<bool, bool> compare(const fractals::view_coords &coords, int power,
                              const reference_ptr &reference) {
  std::atomic<bool> stop = false;
  const auto center = fractals::find_rotational_center(coords, power, stop);
  const auto center2 =
      fractals::find_rotational_center(coords, power, stop, reference);
  assert(center.has_value() == center2.has_value());
  if (center) {
    assert(distance(*center, *center2) < 1e-6);
    assert(center2->r == coords.r);
  }
  const auto m = fractals::find_minibrot(coords, power, 1 / 16.0, stop);
  const auto m2 =
      fractals::find_minibrot(coords, power, 1 / 16.0, stop, reference);
  assert(m.has_value() == m2.has_value());
  if (m) {
    assert(m->period == m2->period);
    assert(std::abs(m->size.ln_r() - m2->size.ln_r()) < 1e-6);
    assert(distance(m->coords, m2->coords) < 1e-6);
  }
  return {center.has_value(), m.has_value()};
}

void test_reference() {
  std::atomic<bool> stop = false;
  for (auto &e : examples) {
    const auto coords = get_coords(e);
    const auto &fractal = e.power == 3 ? mandelbrot3_fractal : mandelbrot_fractal;
    const auto factory = fractal.create();
    const auto expected = find(coords, e.power);

    // The reference isn't at the center of the view if the size is odd
    for (int size : {100, 7}) {
      const auto reference =
          factory->create(coords, size, size + 1, stop)->get_reference_orbit();
      assert(reference && reference->power == e.power);
      assert(is_complete(reference));
      assert(compare(coords, e.power, reference) == std::pair(true, true));

      // It really is used
      const auto moved = fractals::find_rotational_center(
          coords, e.power, stop, make_wrong(reference, 0.1));
      assert(moved && std::abs(distance(*expected, *moved) - 0.1) < 1e-3);
    }

    // Small parts of the image
    const auto reference =
        factory->create(coords, 100, 100, stop)->get_reference_orbit();
    int found = 0;
    for (int i = 0; i < 9; ++i) {
      auto place = coords;
      std::tie(place.x, place.y) =
          coords.map_point(100, 100, 20 + 30 * (i % 3), 20 + 30 * (i / 3));
      place.r = coords.r * 0.25;
      // Navigation uses more iterations than the image
      place.max_iterations = std::max(coords.max_iterations, 50000);
      found += compare(place, e.power, reference).second;
    }
    std::cout << e.name << ": found " << found << " of 9 places" << std::endl;
    assert(found > 0);

    // An image that reuses the previous reference, which isn't at its center
    const auto scrolled = coords.scroll(100, 100, 10, 5);
    compare(scrolled, e.power,
            factory->create(scrolled, 100, 100, stop)->get_reference_orbit());

    // Unsuitable references are ignored, so it doesn't matter that they're wrong
    const auto wrong = make_wrong(reference, 0.1);
    for (auto &other : {coords.zoom(2), coords.zoom(1.0 / 32),
                        coords.scroll(100, 100, 150, 0)})
      compare(other, e.power, wrong);
    compare(coords, 5 - e.power, wrong);

    // The reference is shorter than the period, so has to be replaced
    const int period = fractals::find_minibrot(coords, e.power, 0.5, stop)->period;
    auto shorter = coords;
    shorter.max_iterations = period / 2;
    const auto short_reference =
        fractal.create()->create(shorter, 100, 100, stop)->get_reference_orbit();
    assert(short_reference && !is_complete(short_reference));
    assert(compare(coords, e.power, short_reference) == std::pair(true, true));

    // Cancelled, so the calculation still has the orbit of another view
    stop = true;
    assert(!factory->create(scrolled, 100, 100, stop)->get_reference_orbit());
    assert(!fractals::find_rotational_center(coords, e.power, stop, reference));
    stop = false;
  }

  // Nothing to find, or no reference
  const auto factory = mandelbrot_fractal.create();
  for (fractals::view_coords coords :
       {fractals::view_coords{1.0, 1.0, 1e-12, 500},
        fractals::view_coords{0.05, 0.05, 1e-12, 500}}) {
    const auto reference = factory->create(coords, 100, 100, stop)->get_reference_orbit();
    assert(reference);
    assert(compare(coords, 2, reference) == std::pair(false, false));
  }
  const auto initial = factory->initial_coords();
  assert(!factory->create(initial, 100, 100, stop)->get_reference_orbit());
  assert(!circle_fractal.create()
              ->create(initial, 100, 100, stop)
              ->get_reference_orbit());
}

// The reference is available once the image has been calculated
void test_view_reference() {
  test_listener listener;
  fractals::view_animation view(listener);
  view.set_size(64, 32);
  view.set_fractal(mandelbrot_fractal, true, false);
  assert(!view.get_reference_orbit());

  const auto coords = get_coords(examples[1]);
  view.set_coords(coords, true);
  const auto deadline = std::chrono::steady_clock::now() + 20s;
  reference_ptr reference;
  while (!(reference = view.get_reference_orbit())) {
    assert(std::chrono::steady_clock::now() < deadline);
    std::this_thread::sleep_for(1ms);
  }
  assert(reference->coords.same_view(coords));
  compare(coords, 2, reference);

  view.set_coords(coords.zoom(0.5), false);
  assert(!view.get_reference_orbit());
  compare(coords, 2, reference); // Ours is still valid
}

int main() {
  test_reference();
  test_view_reference();
  test_examples();
  test_not_found();
  test_map_point();
  test_view();
  test_find_minibrot();
  test_no_false_minibrots();
  return 0;
}
