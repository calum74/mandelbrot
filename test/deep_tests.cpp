// Tests very deep views, down to view_coords::min_radius().

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"
#include "rotational_center.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <future>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>

namespace {
using fractals::view_coords;
using Real = view_coords::value_type;
using Complex = std::complex<Real>;
using clock_type = std::chrono::steady_clock;

double seconds_since(clock_type::time_point start) {
  return std::chrono::duration<double>(clock_type::now() - start).count();
}

std::complex<double> to_double(const Complex &z) {
  return {z.real().to_double(), z.imag().to_double()};
}

// Finds a point near c where z_5 = z_4, so there is detail at every scale.
// All of the digits of the result are needed to display it.
Complex find_misiurewicz_point(std::complex<double> guess) {
  Complex c{Real{guess.real()}, Real{guess.imag()}};
  // The derivative is only a double, so each step adds about 50 bits
  for (int step = 0; step < 800; ++step) {
    Complex z{}, previous{};
    std::complex<double> dz = 0, previous_dz = 0;
    for (int i = 0; i < 5; ++i) {
      previous = z;
      previous_dz = dz;
      dz = 2.0 * to_double(z) * dz + 1.0;
      z = numbers::square(z) + c;
    }
    const auto f = z - previous;
    if (is_zero(f.real()) && is_zero(f.imag()))
      break;
    const auto inverse = 1.0 / (dz - previous_dz);
    c = c - f * Complex{Real{inverse.real()}, Real{inverse.imag()}};
  }
  return c;
}

// Calculates the depth without any approximations
double exact_depth(const view_coords &coords, int size, int x, int y) {
  auto [cx, cy] = coords.map_point(size, size, x, y);
  auto orbit =
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
          Complex{cx, cy});
  for (int i = 0; i < coords.max_iterations; ++i, ++orbit) {
    const double norm = numbers::norm(to_double(*orbit));
    if (norm > 65536)
      return i + 1 - std::log2(std::log2(norm));
  }
  return 0;
}

void test_text(const view_coords &coords) {
  auto start = clock_type::now();
  fractals::view_parameters params;
  coords.write(params);
  assert(params.x.size() > 10000);
  assert(params.r == "1e-10000");
  view_coords copy = params;
  std::cout << "Text: " << seconds_since(start) << " seconds" << std::endl;
  assert(copy.r == coords.r);
  // The text is accurate to better than a pixel
  auto p = coords.map_point(1000, 1000, copy);
  assert(std::abs(p.x - 500) < 1 && std::abs(p.y - 500) < 1);
}

void test_accuracy(const view_coords &coords) {
  constexpr int size = 100;
  std::atomic<bool> stop = false;
  auto factory = mandelbrot_fractal.create();
  assert(factory->valid_for(coords));

  auto start = clock_type::now();
  auto calculation = factory->create(coords, size, size, stop);
  std::cout << "Reference orbit: " << seconds_since(start) << " seconds"
            << std::endl;

  // The exact values are slow, so only use a few points
  constexpr int points = 4;
  std::vector<double> expected(points), actual(points);
  std::vector<std::thread> threads;
  start = clock_type::now();
  for (int i = 0; i < points; ++i)
    threads.emplace_back([&, i] {
      const int x = 7 + 25 * i, y = (13 + 37 * i) % size;
      expected[i] = exact_depth(coords, size, x, y);
      actual[i] = calculation->calculate(x, y);
    });
  for (auto &t : threads)
    t.join();
  std::cout << "Exact points: " << seconds_since(start) << " seconds"
            << std::endl;

  double min = INFINITY, max = 0;
  for (int i = 0; i < points; ++i) {
    std::cout << "  " << expected[i] << " " << actual[i] << std::endl;
    assert(expected[i] > 0);
    assert(std::abs(expected[i] - actual[i]) < 0.01);
    min = std::min(min, expected[i]);
    max = std::max(max, expected[i]);
  }
  assert(max > min + 1); // This isn't a blank image
}

void test_center(const view_coords &coords) {
  std::atomic<bool> stop = false;
  auto start = clock_type::now();
  auto center = fractals::find_rotational_center(coords, 2, stop);
  std::cout << "Center: " << seconds_since(start) << " seconds" << std::endl;
  assert(center);
  auto p = coords.map_point(100, 100, *center);
  std::cout << "  at " << p.x << "," << p.y << std::endl;
  assert(p.x >= 0 && p.x <= 100 && p.y >= 0 && p.y <= 100);
  assert(p.x != 50 || p.y != 50);

  // Much faster if there is already an image
  const auto calculation = mandelbrot_fractal.create()->create(coords, 100, 100, stop);
  const auto reference = calculation->get_reference_orbit();
  assert(reference);
  start = clock_type::now();
  const auto center2 = fractals::find_rotational_center(coords, 2, stop, reference);
  std::cout << "Center using a reference orbit: " << seconds_since(start)
            << " seconds" << std::endl;
  assert(center2);
  const auto p2 = coords.map_point(100, 100, *center2);
  assert(std::abs(p.x - p2.x) < 1e-6 && std::abs(p.y - p2.y) < 1e-6);
}

view_coords get_coords(const char *x, const char *y, const char *r,
                       int max_iterations) {
  fractals::view_parameters params;
  params.x = x;
  params.y = y;
  params.r = r;
  params.max_iterations = max_iterations;
  return params;
}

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
} // namespace

int main() {
  test_very_deep_depths();

  auto c = find_misiurewicz_point({-0.10109636384562, 0.95628651080914});
  std::cout << "c = " << to_double(c) << std::endl;
  const view_coords coords{c.real(), c.imag(), view_coords::min_radius(),
                           200000};
  test_text(coords);

  // One for each of the largest precisions
  for (const char *r : {"1e-2000", "1e-4000"}) {
    auto shallower = coords;
    std::stringstream(r) >> shallower.r;
    std::cout << r << std::endl;
    test_accuracy(shallower);
  }

  // These are slow, so do them at the same time
  auto center = std::async(std::launch::async, [&] { test_center(coords); });
  test_accuracy(coords);
  center.get();
}
