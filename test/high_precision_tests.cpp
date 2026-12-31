// Tests for high_precision_real, at sizes either side of the transition to
// Karatsuba multiplication.

#include "numbers/complex_number.hpp"
#include "numbers/high_precision_real.hpp"

#undef NDEBUG
#include <cassert>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>

using numbers::high_precision_real;

constexpr auto max_part = ~std::uint64_t(0);
std::mt19937_64 rng(54321);

// A number with the given number of parts, including the integer part.
template <int Parts> using real = high_precision_real<64 * (Parts - 1)>;

template <int N> high_precision_real<N> make_random() {
  high_precision_real<N> result;
  bool extreme = rng() % 2; // Generate long carry chains
  for (int i = 1; i < result.size(); ++i)
    result[i] = !extreme ? rng() : rng() % 2 ? max_part : 0;
  result[0] = rng() % 1000;
  result.negative() = rng() % 2;
  if (is_zero(result))
    result.negative() = false;
  return result;
}

// The difference is at most `tolerance` units in the last part
template <int N>
void assert_close(const high_precision_real<N> &a,
                  const high_precision_real<N> &b, std::uint64_t tolerance) {
  auto d = a - b;
  for (int i = 0; i < d.size() - 1; ++i)
    assert(d[i] == 0);
  assert(d[d.size() - 1] <= tolerance);
}

template <int N> void test_carry_propagation() {
  using R = high_precision_real<N>;
  const int last = R::parts - 1;
  R ulp, almost_one;
  ulp[last] = 1;
  for (int i = 1; i <= last; ++i)
    almost_one[i] = max_part;

  assert(almost_one + ulp == R{1});
  assert(R{1} - ulp == almost_one);
  assert(R{1} - almost_one == ulp);
  assert(ulp - R{1} == -almost_one);

  // A carry into a part that is already full in both numbers
  auto sum = almost_one + almost_one;
  assert(sum == R{2} - ulp - ulp);

  // A borrow from a part where both numbers are equal
  if constexpr (R::parts > 2) {
    R a, b;
    a[0] = 2;
    a[1] = b[1] = 5;
    b[0] = 1;
    b[last] += 1;
    auto d = a - b;
    assert(d + b == a);
    assert(d < R{1});
  }
}

template <int N> void test_add_subtract() {
  using R = high_precision_real<N>;
  for (int i = 0; i < 100; ++i) {
    auto a = make_random<N>(), b = make_random<N>(), c = make_random<N>();
    assert(a + b == b + a);
    assert((a + b) + c == a + (b + c));
    assert(a + b - b == a);
    assert(a - b == -(b - a));
    assert(a - a == R{0});
    assert((a < b) == (a - b).negative());
    assert((a >= b) == !(a < b));
    auto d = a;
    d += b;
    assert(d == a + b);
    d -= b;
    assert(d == a);
  }
}

template <int N> void test_multiply() {
  using R = high_precision_real<N>;
  const R zero, one{1};

  // Small integers are exact
  assert(R{6} * R{7} == R{42});
  assert(R{-6} * R{7} == R{-42});
  assert(R{-6} * R{-7} == R{42});
  assert(R{1.5} * R{-0.25} == R{-0.375});

  // (1-u)^2 = 1 - 2u + u^2
  R ulp;
  ulp[R::parts - 1] = 1;
  assert_close((one - ulp) * (one - ulp), one - ulp - ulp, R::parts);

  for (int i = 0; i < 50; ++i) {
    auto a = make_random<N>(), b = make_random<N>(), c = make_random<N>();

    assert(a * b == b * a);
    assert(-a * b == -(a * b));
    assert(-a * -b == a * b);
    assert(a * one == a);
    assert(one * a == a);
    assert(a * zero == zero);
    assert(!(-a * zero).negative());
    assert(a * R{2} == a + a);
    assert(a * R{2} == 2 * a);
    assert(a * R{3} == a + a + a);

    // *= , including when both arguments are the same object
    auto d = a;
    d *= b;
    assert(d == a * b);
    d = a;
    d *= d;
    assert(d == a * a);

    // Multiplying by a power of 2 is a shift
    int shift = rng() % N;
    assert(a * (one >> shift) == a >> shift);

    // Multiplying by a double, which can be large, small or negative
    double x = std::ldexp(double(rng() >> 11), int(rng() % 80) - 75);
    if (rng() % 2)
      x = -x;
    // R{x} is rounded, and c magnifies this by up to 1000
    assert_close(c * x, c * R{x}, 1000 + R::parts);
    // Small enough that R{x} would have lost some of its bits
    if (N <= 1000) // In the range of a double
      assert(one * std::ldexp(3.0, -N) == (R{3} >> N));
    assert(a * 0.0 == zero && !(a * 0.0).negative());
    assert(a * 1.0 == a && a * -1.0 == -a);

    // Integers up to 1000 magnify the truncation errors
    const std::uint64_t tolerance = 10000 * R::parts;
    assert_close(a * (b + c), a * b + a * c, tolerance);
    assert_close((a + b) * (a - b), a * a - b * b, tolerance);
    assert_close((a * b) * c, a * (b * c), tolerance);
  }

  // Compare with a higher precision
  using R2 = high_precision_real<N + 640>;
  for (int i = 0; i < 50; ++i) {
    auto a = make_random<N>(), b = make_random<N>();
    assert_close(a * b, R(R2(a) * R2(b)), R::parts);
  }
}

template <int N> void test_inverse() {
  using R = high_precision_real<N>;
  for (int i = 0; i < 5; ++i) {
    auto a = make_random<N>();
    if (a[0] == 0)
      a[0] = 1;
    assert_close(a * inverse(a), R{1}, 0xffffff);
  }
}

template <int N> void test_shift() {
  using R = high_precision_real<N>;
  assert(R{1} << 3 == R{8});
  assert(R{8} >> 3 == R{1});
  assert(R{1} >> 1 == R{0.5});
  assert(R{3} / 2 == R{1.5});
  for (int shift : {0, 1, 63, 64, N - 1})
    assert((R{1} >> shift) << shift == R{1});
}

template <int N> void test_text() {
  using R = high_precision_real<N>;
  auto parse = [](const std::string &str) {
    std::stringstream ss(str);
    R r;
    ss >> r;
    return r;
  };
  assert(parse("0") == R{0});
  assert(parse("-12") == R{-12});

  // Parsing rounds down
  const std::uint64_t tolerance = 2;
  assert_close(parse("0.5"), R{0.5}, tolerance);
  assert_close(parse("-3.25"), R{-3.25}, tolerance);
  assert_close(parse("1.25e1"), R{12.5}, tolerance);
  assert_close(parse("125e-2"), R{1.25}, tolerance);
  assert(parse("0.00125e5") == R{125});
  assert(parse("1e3") == R{1000});
  assert(parse("12.5e0") == parse("12.5"));
  assert_close(parse("0.0000000000000000000025e20"), R{0.25}, tolerance);
  assert(parse("1e-1000000000") == R{0});
  assert(parse("") == R{0});
  // Zeros that span several steps
  assert(parse("0." + std::string(25, '0') + "1") == parse("1e-26"));
  {
    std::stringstream ss;
    ss << std::setprecision(17) << R{0.0000152587890625}; // 2^-16
    auto text = ss.str();
    if (R::parts > 2)
      assert(text == "0.00001525878906250");
  }

  auto a = make_random<N>();
  std::stringstream ss;
  ss << std::setprecision(100000) << a;
  R b;
  ss >> b;
  // Output is truncated to (slightly fewer than) the available digits
  auto error = a - b;
  error.negative() = false;
  assert(error < R{1} >> (N * 99 / 100 - 8));
}

// sqrt(2) by Newton-Raphson, checked against the known digits
void test_known_digits() {
  using R = real<65>;
  R x{1.4142135623730951};
  for (int i = 0; i < 8; ++i)
    x = (x + R{2} * inverse(x)) / 2;
  assert_close(x * x, R{2}, 0xffffff);
  std::stringstream ss;
  ss << std::setprecision(60) << x;
  assert(ss.str() ==
         "1.414213562373095048801688724209698078569671875376948073176679");
}

template <int Parts> void test() {
  constexpr int N = 64 * (Parts - 1);
  static_assert(high_precision_real<N>::parts == Parts);
  test_carry_propagation<N>();
  test_add_subtract<N>();
  test_multiply<N>();
  test_inverse<N>();
  test_shift<N>();
  test_text<N>();
}

template <int Parts> void test_square() {
  for (int i = 0; i < 1000; ++i) {
    auto x = make_random<64 * (Parts - 1)>(), y = make_random<64 * (Parts - 1)>();
    auto s = numbers::square(std::complex<real<Parts>>{x, y});
    assert_close(s.real(), x * x - y * y, 4 * Parts);
    assert_close(s.imag(), 2 * (x * y), 4 * Parts);
  }
}

// Using only some of the parts is the same as using a smaller type
template <int Used, int Parts> void test_variable_precision() {
  using Small = real<Used>;
  using Large = real<Parts>;
  auto check = [](const Large &actual, const Small &expected) {
    for (int i = 0; i < Parts; ++i)
      assert(actual[i] == (i < Used ? expected[i] : 0));
    assert(actual.negative() == expected.negative());
  };
  assert(numbers::parts_needed(Large{}, 64 * (Used - 1)) == Used);
  assert(numbers::parts_needed(Large{}, 64 * (Used - 1) - 63) == Used);
  assert(numbers::parts_needed(Large{}, 1000000) == Parts);
  for (int i = 0; i < 1000; ++i) {
    const auto a = make_random<64 * (Parts - 1)>(),
               b = i % 10 ? make_random<64 * (Parts - 1)>() : a;
    const Small x{a}, y{b};
    check(multiply(a, b, Used), x * y);
    check(add(a, b, Used), x + y);
    check(add(a, b, Used, true), x - y);
    // These can both be too small by a few units in the last part
    const Large error = add(square(a, Used), multiply(a, a, Used), Used, true);
    for (int i = 0; i < Used - 1; ++i)
      assert(error[i] == 0);
    assert(error[Used - 1] <= Used);
    // These can use a different algorithm, so be rounded differently. The errors
    // are multiplied by a and b, which are less than 1000.
    auto check_close = [&](const Large &actual, const Small &expected,
                           std::uint64_t max_error) {
      const Large e = add(actual, Large{expected}, Used, true);
      for (int i = 0; i < Used - 1; ++i)
        assert(e[i] == 0);
      assert(e[Used - 1] <= max_error);
      for (int i = Used; i < Parts; ++i)
        assert(actual[i] == 0);
    };
    const std::complex<Large> z{a, b};
    const std::complex<Small> w{x, y};
    const auto z2 = numbers::pow<2>(z, Used), z3 = numbers::pow<3>(z, Used);
    const auto w2 = numbers::pow<2>(w), w3 = numbers::pow<3>(w);
    check_close(z2.real(), w2.real(), 4 * Used);
    check_close(z2.imag(), w2.imag(), 4 * Used);
    check_close(z3.real(), w3.real(), 10000 * Used);
    check_close(z3.imag(), w3.imag(), 10000 * Used);
  }
}

int main() {
  test_variable_precision<4, 11>();
  test_variable_precision<6, 11>();
  test_variable_precision<7, 11>();
  test_variable_precision<11, 11>();
  test_variable_precision<25, 65>();
  test_variable_precision<52, 65>();

  test_square<3>();
  test_square<11>();
  test_square<65>();

  constexpr int threshold = numbers::detail::high_mul_karatsuba_threshold;

  test<2>();
  test<3>();
  test<5>();
  test<11>();
  test<17>();
  test<threshold - 1>();
  test<threshold>();
  test<threshold + 1>();
  test<33>();
  test<65>();
  test<129>();
  test<522>(); // The largest used by generate_fractal()
  test_known_digits();
  std::cout << "All high precision tests passed\n";
}
