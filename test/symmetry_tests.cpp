// Tests copying pixels in views with a rotational symmetry.

#include "circle.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "pixel_symmetry.hpp"
#include "rotational_center.hpp"
#include "view.hpp"
#include "view_listener.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <iostream>
#include <mutex>
#include <set>
#include <thread>

using namespace std::literals::chrono_literals;
using fractals::pixel_symmetry;

namespace {
// A pattern with an exact symmetry around (cx,cy), up to a given radius
class test_calculation : public fractals::fractal_calculation {
public:
  double cx, cy, radius;
  int order;

  double calculate(int, int) const override { return 1; }
  void initialize(const view_coords &, int, int, std::atomic<bool> &) override {
  }
  double distance_between_matches(double x1, double y1, double x2, double y2,
                                  std::atomic<bool> &) const override {
    double u1 = x1 - cx, v1 = y1 - cy, u2 = x2 - cx, v2 = y2 - cy;
    double best = std::numeric_limits<double>::infinity();
    if (std::hypot(u1, v1) < radius)
      for (int i = 0; i < 4; i += 4 / order) {
        best = std::min(best, std::hypot(u1 - u2, v1 - v2));
        for (int j = 0; j < 4 / order; ++j)
          u1 = std::exchange(v1, -u1);
      }
    return best;
  }
};

std::optional<pixel_symmetry>
find(const test_calculation &c, int w, int h, int power = 2, double aspect = 1,
     std::optional<pixel_symmetry::grid_shift> shift = std::nullopt) {
  std::atomic<bool> stop = false;
  return pixel_symmetry::find(c, w, h, c.cx, c.cy, power, aspect, shift, 4,
                              stop);
}

void test_copies() {
  constexpr int w = 120, h = 90;
  for (int order : {2, 4})
    for (double cx : {60.0, 60.3, 60.5, 41.77, 3.2})
      for (double cy : {45.0, 45.4, 44.5, 70.9}) {
        test_calculation c;
        c.cx = cx;
        c.cy = cy;
        c.radius = 1000;
        c.order = order;
        auto s = find(c, w, h);
        assert(s);
        auto shift = s->shift();
        assert(std::hypot(shift.x, shift.y) <= 0.5 + 1e-9);

        int copied = 0, missed = 0;
        for (int y = 0; y < h; ++y)
          for (int x = 0; x < w; ++x) {
            assert(s->order(x, y) <= order);
            if (s->order(x, y) == 1) {
              // Should only happen if the opposite pixel isn't visible
              double x2 = 2 * (cx - shift.x) - x, y2 = 2 * (cy - shift.y) - y;
              missed += x2 >= 0 && x2 < w && y2 >= 0 && y2 < h;
            }
            std::set<std::pair<int, int>> all{{x, y}};
            s->for_each_copy(x, y, [&](int x2, int y2, auto) {
              assert(x2 >= 0 && x2 < w && y2 >= 0 && y2 < h);
              all.insert({x2, y2});
              // The shifted pixels are exactly the same distance from the center
              auto d = [&](int x, int y) {
                return std::hypot(x + shift.x - cx, y + shift.y - cy);
              };
              assert(std::abs(d(x, y) - d(x2, y2)) < 1e-9);
              // Every pixel is a copy of its copies
              bool found = false;
              s->for_each_copy(x2, y2, [&](int x3, int y3, auto) {
                found |= x3 == x && y3 == y;
              });
              assert(found);
            });
            assert(all.size() <= order);
            copied += all.size() > 1;
          }
        assert(copied > 0);
        assert(missed < w * h / 100);
      }
}

void test_limits() {
  test_calculation c;
  c.cx = 50;
  c.cy = 40;
  c.radius = 20;
  c.order = 2;

  // Only the middle is symmetrical
  auto s = find(c, 100, 80);
  assert(s && s->order(50, 45) == 2 && s->order(50, 79) == 1);
  assert(s->saving() > 0.01 && s->saving() < 0.1);

  c.radius = 1000;
  s = find(c, 100, 80);
  assert(s && std::abs(s->saving() - 0.5) < 0.02);

  // There are only half turns if the pixels aren't square
  c.order = 4;
  s = find(c, 100, 80);
  assert(s && s->order(10, 10) == 4);
  s = find(c, 100, 80, 2, 2.0);
  assert(s && s->order(10, 10) == 2);

  assert(!find(c, 100, 80, 3));
  assert(!find(c, 100, 80, 0));

  // The grid can't move
  assert(find(c, 100, 80, 2, 1, pixel_symmetry::grid_shift{0, 0}));
  assert(!find(c, 100, 80, 2, 1, pixel_symmetry::grid_shift{0.2, 0}));
}

class test_listener : public fractals::view_listener {
public:
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void animation_finished(const fractals::calculation_metrics &) override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    std::lock_guard<std::mutex> lock(mutex);
    metrics = m;
    ++finished;
    condition.notify_one();
  }

  // Waits for all of the calculations started since the last call to wait().
  // The number is needed because an interrupted calculation also finishes, and
  // can be complete if it was interrupted too late.
  fractals::calculation_metrics wait(int calculations = 1) {
    std::unique_lock<std::mutex> lock(mutex);
    bool ok = condition.wait_for(lock, 60s,
                                 [&] { return finished >= calculations; });
    assert(ok);
    assert(finished == calculations);
    assert(metrics.fully_evaluated);
    finished = 0;
    return metrics;
  }

private:
  std::mutex mutex;
  std::condition_variable condition;
  fractals::calculation_metrics metrics;
  int finished = 0;
};

fractals::view_coords get_coords(const char *x, const char *y, const char *r,
                                 int max_iterations) {
  fractals::view_parameters params;
  params.x = x;
  params.y = y;
  params.r = r;
  params.max_iterations = max_iterations;
  return params;
}

const auto myosis = get_coords(
    "-1.7685349126552966812766707704232787739755234828804185844454478507",
    "0.0032386122989633924064054922316886604894171641045772280014581968",
    "3.02e-61", 4038);

// The orbits in this view get too close to 0 for a double.
// Magnum Opus Ex, by stardust4ever
const auto magnum_opus = get_coords(
    "-1.479796270901760024425279934770411525645551054432599517909807632824286"
    "254403907594526888466099962805022975196472549771681831234491695559852583"
    "955204986197762293872769474806903995564259040667568599770094112637937857"
    "082198756105097445619350756966793793114467432032937799346574014461957202"
    "648890738272675810429928192557139660619600296009564885280394001101360257"
    "346740494235037815372540293867629743448774089362874648952714837834757261"
    "669647915507055305674126984656711318786930953070950608370461895219919337"
    "664617433737293352968231749583061758258422599662604722098000000314666116"
    "027436011175894993211309068159162773679207450814155503083614827290221363"
    "244089017194859887036603611917809816800212447293119967557597851563066664"
    "929812719639801868841093522201098388080690835201401107775907424916066058"
    "853196986343451890576206748447874886892854877837677243840549640075772999"
    "621830901631124562599208718790588491784049700616627605181650170566542555"
    "5290511990241",
    "-0.001199443952813447746281973233374468444560314114132538362037569205657"
    "422216739564521471119107626453330996365067987088146663639996715939831819"
    "152248618042255824652268918299630897525386638029428706473920898358506195"
    "494798092175170947056508005125898188455476513341931256963209945768517999"
    "965001667076299333644684423677803421525767262584878869446028206903966564"
    "433218075051021122916794800140935842945782240831852572867457930764602730"
    "848767321435032630795018827988435399501930146465253643324698819626072050"
    "948659258653511129505375425645487770269836685433774043137622036169207385"
    "516752176231241602743976595972075603320408006389794749279655916354541539"
    "782745462023161731064232067674198549286361618303087153045942207147851253"
    "894840762493307442181404211167174928186254424413376758234084677871757029"
    "117172134794379472434314696191681618264140322839436244764371856772842373"
    "936969861577709408726036547469130011417964191068834221715324766522573823"
    "1917222640683",
    "9.5e-944", 400000);

void test_very_deep() {
  constexpr int w = 200, h = 140;
  std::atomic<bool> stop = false;
  auto center = fractals::find_rotational_center(magnum_opus, 2, stop);
  assert(center);
  auto p = magnum_opus.map_point(w, h, *center);
  auto calculation = mandelbrot_fractal.create()->create(magnum_opus, w, h, stop);
  for (double r : {5, 20, 60}) {
    double u = 0.8 * r, v = 0.6 * r;
    auto half_turn = calculation->distance_between_matches(
        p.x + u, p.y + v, p.x - u, p.y - v, stop);
    auto unrelated = calculation->distance_between_matches(
        p.x + u, p.y + v, p.x + v, p.y + v, stop);
    std::cout << "Very deep: distance " << half_turn << ", unrelated "
              << unrelated << std::endl;
    assert(half_turn < 0.1);
    assert(unrelated > 0.5);
  }
}

// The orbits pass so close to 0 that epsilon underflows a double, which must not
// collapse every point onto the reference orbit.
void test_very_deep_depths() {
  constexpr int w = 200, h = 140;
  std::atomic<bool> stop = false;
  auto calculation = mandelbrot_fractal.create()->create(magnum_opus, w, h, stop);

  // Compare with depths calculated entirely in high precision
  struct {
    int x, y;
    double depth;
  } expected[] = {{100, 70, 378420.099}, {60, 110, 378081.778},
                  {190, 130, 377925.661}, {120, 75, 377943.041},
                  {95, 60, 378064.980}, {30, 70, 377346.250}};
  for (auto &e : expected) {
    double depth = calculation->calculate(e.x, e.y);
    std::cout << "Very deep: depth " << depth << ", expected " << e.depth
              << std::endl;
    assert(std::abs(depth - e.depth) < 5);
  }
}

constexpr int width = 200, height = 140;

// The view only waits briefly for a new center, so on a busy machine it can
// correctly give up and calculate every pixel. Allow a few attempts.
constexpr int max_attempts = 20;

// The proportion of pixels that are different to a normal calculation of the
// same points
double errors(const fractals::view &view, const fractals::fractal &fractal,
              double shift_x, double shift_y) {
  std::atomic<bool> stop = false;
  auto factory = fractal.create();
  auto calculation =
      factory->create(view.get_coords(), view.width(), view.height(), stop);
  calculation->set_grid_shift(shift_x, shift_y);
  int count = 0, sloping = 0, wrong_slopes = 0;
  for (int y = 0; y < view.height(); ++y)
    for (int x = 0; x < view.width(); ++x) {
      const auto &p = view.values(x, y);
      assert(p.error == 0);
      const auto expected = calculation->calculate_slope(x, y);
      count += std::abs(p.value - expected.value) > 0.5;
      const double slope = std::hypot(expected.dx, expected.dy);
      // Steeper slopes are limited
      if (slope > 0 && slope < 2) {
        ++sloping;
        // Copied pixels aren't in exactly the same place
        wrong_slopes +=
            std::hypot(p.dx - expected.dx, p.dy - expected.dy) > 0.5 * slope;
      }
    }
  std::cout << "Wrong slopes: " << wrong_slopes << " of " << sloping
            << std::endl;
  assert(wrong_slopes <= 0.05 * sloping);
  return double(count) / (view.width() * view.height());
}

double saving(const fractals::calculation_metrics &m) {
  return double(m.points_copied) / m.points_calculated;
}

// The largest saving if the whole view is unchanged by a half turn
double best_saving(const fractals::view_coords &c, int w, int h) {
  std::atomic<bool> stop = false;
  static const auto center = fractals::find_rotational_center(myosis, 2, stop);
  assert(center);
  auto p = c.map_point(w, h, *center);
  int count = 0;
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      double x2 = 2 * p.x - x, y2 = 2 * p.y - y;
      count += x2 >= 0 && x2 < w && y2 >= 0 && y2 < h;
    }
  return 0.5 * count / (w * h);
}

void test_view(bool orbit_tree) {
  std::cout << (orbit_tree ? "Using" : "Without") << " an orbit tree:\n";
  test_listener listener;
  fractals::view view;
  view.set_listener(&listener);
  view.enable_orbit_tree(orbit_tree);
  view.set_fractal(mandelbrot_fractal, true, false);
  view.set_size(width, height);

  enum expected { none, any, best };
  auto verify = [&](const char *name, expected saved,
                    const fractals::calculation_metrics &m) {
    auto shift = view.get_grid_shift();
    double e = errors(view, mandelbrot_fractal, shift.x, shift.y);
    std::cout << name << ": copied " << saving(m) << " of "
              << m.points_calculated << ", errors " << e << ", shift "
              << shift.x << "," << shift.y << std::endl;
    assert(e < 0.002);
    if (saved == none)
      assert(m.points_copied == 0);
    if (saved == best)
      assert(saving(m) >
             0.98 * best_saving(view.get_coords(), view.width(), view.height()));
  };
  auto check = [&](const char *name, expected saved, int calculations = 1) {
    auto m = listener.wait(calculations);
    verify(name, saved, m);
    return m;
  };

  fractals::calculation_metrics m = {};
  for (int i = 0; i < max_attempts && m.points_copied == 0; ++i) {
    // Forget the previous orbits
    view.set_fractal(mandelbrot_fractal, true, false);
    view.set_coords(myosis, true);
    m = listener.wait();
  }
  verify("Symmetrical", best, m);
  assert(m.points_calculated == width * height);
  assert(view.get_coords().x == myosis.x && view.get_coords().y == myosis.y);

  // Keeps the existing pixels
  view.scroll(7, -5);
  m = check("Scrolled", any);
  assert(m.points_calculated < width * height / 5);
  view.scroll(-20, 11);
  check("Scrolled again", any);

  // Uses the previous center
  view.zoom(width / 2, height / 2, 0.5);
  check("Zoomed in", best);
  view.zoom(20, 30, 2);
  check("Zoomed out", best);

  // Interrupted calculations
  constexpr int interruptions = 30;
  for (int i = 0; i < interruptions; ++i) {
    view.scroll(i % 3 - 1, 1);
    std::this_thread::sleep_for(std::chrono::milliseconds(i));
  }
  view.scroll(1, 1);
  check("Interrupted", any, interruptions + 1);

  view.set_size(height, width);
  view.set_coords(myosis, true);
  check("Resized", best);
  view.set_size(width, height / 2, 2.0);
  view.set_coords(myosis, true);
  check("Tall pixels", best);
  view.set_size(width, height);

  view.enable_symmetry(false);
  view.set_coords(myosis, true);
  check("Disabled", none);
  assert(view.get_grid_shift().x == 0 && view.get_grid_shift().y == 0);
  view.enable_symmetry(true);

  view.set_coords({-0.6, 0.3, 1.5, 500}, true);
  check("Not symmetrical", none);

  view.set_fractal(mandelbrot3_fractal, true, true);
  assert(listener.wait().points_copied == 0);
  view.set_fractal(circle_fractal, true, true);
  assert(listener.wait().points_copied == 0);
}
// Makes smooth_calculation too slow to finish
std::atomic<bool> slow_calculation = false;

// A smooth pattern around the same center as the view `myosis`
class smooth_calculation : public fractals::fractal_calculation {
public:
  double cx, cy, scale, shift_x = 0, shift_y = 0;

  smooth_calculation(const view_coords &c, int w, int h) {
    std::atomic<bool> stop = false;
    auto center = fractals::find_rotational_center(myosis, 2, stop);
    auto p = c.map_point(w, h, *center);
    cx = p.x;
    cy = p.y;
    scale = (c.radius() / myosis.radius()).to_double();
  }
  double calculate(int x, int y) const override {
    if (slow_calculation)
      std::this_thread::sleep_for(20ms);
    double u = scale * (x + shift_x - cx), v = scale * (y + shift_y - cy);
    return 1000 + (u * u + v * v) / 50;
  }
  void initialize(const view_coords &, int, int, std::atomic<bool> &) override {
  }
  void set_grid_shift(double x, double y) override {
    shift_x = x;
    shift_y = y;
  }
  double distance_between_matches(double, double, double, double,
                                  std::atomic<bool> &) const override {
    return 0;
  }
};

class smooth_factory : public fractals::fractal_calculation_factory {
public:
  std::string name() const override { return "smooth"; }
  std::string family() const override { return "smooth"; }
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &c, int w, int h,
         std::atomic<bool> &) const override {
    return std::make_shared<smooth_calculation>(c, w, h);
  }
  fractals::view_coords initial_coords() const override { return myosis; }
  bool valid_for(const fractals::view_coords &) const override { return true; }
  int power() const override { return 2; }
};

class smooth_fractal : public fractals::fractal {
public:
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<smooth_factory>();
  }
  std::string name() const override { return "smooth"; }
  std::string family() const override { return "smooth"; }
};

// Follows a smooth pattern during a zoom, to check that the image doesn't jump
// when the animation is replaced by the calculated image.
class animation_listener : public fractals::view_listener {
public:
  fractals::view *view = nullptr;
  fractals::view_pixmap last_frame, final_frame;
  std::atomic<bool> finished = false, calculated = false;

  void calculation_started(numbers::radius, int) override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    calculated = m.fully_evaluated;
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
  void values_changed() override {
    if (finished)
      return;
    if (view->is_animating())
      last_frame = view->values;
    else if (calculated && view->values(0, 0).error == 0) {
      final_frame = view->values;
      finished = true;
    }
  }
};

struct paraboloid {
  double x, y; // Where the gradient is 0
  double curvature;
};

// Finds the position and size of the pattern in smooth_calculation, using a
// least squares fit of its gradient
paraboloid fit_paraboloid(const fractals::view_pixmap &v) {
  double n = 0, sx = 0, sy = 0, sr = 0, sgx = 0, sgy = 0, sg = 0;
  for (int y = 1; y < v.height() - 1; ++y)
    for (int x = 1; x < v.width() - 1; ++x) {
      double gx = (v(x + 1, y).value - v(x - 1, y).value) / 2;
      double gy = (v(x, y + 1).value - v(x, y - 1).value) / 2;
      if (std::isnan(gx) || std::isnan(gy))
        continue;
      ++n;
      sx += x;
      sy += y;
      sr += double(x) * x + double(y) * y;
      sgx += gx;
      sgy += gy;
      sg += gx * x + gy * y;
    }
  assert(n > 0);
  double curvature =
      (sg - (sgx * sx + sgy * sy) / n) / (sr - (sx * sx + sy * sy) / n);
  return {(sx - sgx / curvature) / n, (sy - sgy / curvature) / n, curvature};
}

void test_animation() {
  constexpr int zoom_x = 63, zoom_y = 51;
  for (bool symmetry : {false, true}) {
    animation_listener listener;
    fractals::view view;
    listener.view = &view;
    view.set_listener(&listener);
    view.set_fractal(smooth_fractal{}, true, false);
    view.set_size(width, height);
    view.enable_symmetry(symmetry);
    listener.finished = true;
    fractals::pixel_symmetry::grid_shift shift0;
    for (int i = 0; i < max_attempts; ++i) {
      listener.calculated = false;
      view.set_coords(myosis, true);
      while (!listener.calculated)
        std::this_thread::sleep_for(1ms);
      shift0 = view.get_grid_shift();
      if (!symmetry || std::hypot(shift0.x, shift0.y) > 0)
        break;
    }
    std::this_thread::sleep_for(20ms);
    listener.calculated = false;
    listener.finished = false;
    view.animate_to(zoom_x, zoom_y, 700ms, true);
    auto deadline = std::chrono::steady_clock::now() + 20s;
    while (!listener.finished) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(5ms);
    }
    auto shift1 = view.get_grid_shift();

    // Every frame of the zoom, including the final image, has the same fixed
    // point. This isn't quite (zoom_x,zoom_y) because the grid also moves.
    const double fixed_x = zoom_x + shift1.x - 2 * shift0.x;
    const double fixed_y = zoom_y + shift1.y - 2 * shift0.y;

    // The last frame can be some time before the end of the zoom, particularly
    // on a slow machine. So find the scale between the frames, and then the
    // displacement (in pixels) of the fixed point.
    auto a = fit_paraboloid(listener.last_frame);
    auto b = fit_paraboloid(listener.final_frame);
    const double scale = std::sqrt(a.curvature / b.curvature);
    double jump = std::hypot(b.x - fixed_x - scale * (a.x - fixed_x),
                             b.y - fixed_y - scale * (a.y - fixed_y));
    std::cout << "Animation with symmetry " << symmetry << ": shift "
              << shift0.x << "," << shift0.y << " -> " << shift1.x << ","
              << shift1.y << ", scale " << scale << ", jump " << jump
              << " pixels" << std::endl;
    assert((std::hypot(shift1.x, shift1.y) > 0) == symmetry);
    assert(jump < 0.02);
  }
}
// Zooms repeatedly into the center of the view without waiting for the
// calculation, to check that the old pixels don't drift away from the center.
void test_drift() {
  std::atomic<bool> stop = false;
  auto pattern_center = fractals::find_rotational_center(myosis, 2, stop);
  assert(pattern_center);
  for (bool symmetry : {false, true})
    for (int w : {width, width + 1})
      for (int h : {height, height + 1}) {
        animation_listener listener;
        fractals::view view;
        listener.view = &view;
        listener.finished = true;
        view.set_listener(&listener);
        view.set_fractal(smooth_fractal{}, true, false);
        view.set_size(w, h);
        view.enable_symmetry(symmetry);
        slow_calculation = false;
        view.set_coords(myosis, true);
        while (!listener.calculated)
          std::this_thread::sleep_for(1ms);
        std::this_thread::sleep_for(20ms);

        slow_calculation = true;
        for (int i = 0; i < 4; ++i) {
          auto center = *pattern_center;
          center.r = view.get_coords().r * 0.5;
          view.animate_to(center, 100ms, false);
          while (view.is_animating())
            std::this_thread::sleep_for(1ms);
          std::this_thread::sleep_for(20ms);
        }

        // The values are a paraboloid, so find where its gradient is 0
        auto &v = view.values;
        auto vertex = [](int n, auto gradient) {
          double sx = 0, sy = 0, sxx = 0, sxy = 0;
          int count = 0;
          for (int i = n / 4; i < n - n / 4; ++i, ++count) {
            double g = gradient(i);
            sx += i, sy += g, sxx += double(i) * i, sxy += i * g;
          }
          double slope = (count * sxy - sx * sy) / (count * sxx - sx * sx);
          return (sx - sy / slope) / count;
        };
        auto shift = view.get_grid_shift();
        double dx = vertex(w, [&](int x) {
          return v(x + 1, h / 2).value - v(x - 1, h / 2).value;
        }) + shift.x - w / 2.0;
        double dy = vertex(h, [&](int y) {
          return v(w / 2, y + 1).value - v(w / 2, y - 1).value;
        }) + shift.y - h / 2.0;
        std::cout << "Drift with symmetry " << symmetry << ", size " << w << "x"
                  << h << ", shift " << shift.x << "," << shift.y << ": " << dx
                  << "," << dy << " pixels" << std::endl;
        assert(std::hypot(dx, dy) < 0.5);
      }
  slow_calculation = false;
}
} // namespace

int main() {
  test_copies();
  test_limits();
  test_very_deep();
  test_very_deep_depths();
  test_view(false);
  test_view(true);
  test_animation();
  test_drift();
  return 0;
}
