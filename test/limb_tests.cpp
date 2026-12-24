// Tests for limb_arithmetic.hpp, in particular Karatsuba multiplication.

#include "numbers/limb_arithmetic.hpp"

#undef NDEBUG
#include <algorithm>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>

using namespace numbers::detail;
using limbs = std::vector<limb>;

constexpr limb max_limb = ~limb(0);
constexpr limb canary = 0xdeadbeefcafef00dull;

std::mt19937_64 rng(12345);

// Random numbers, biased towards those that generate long carry chains.
limbs make_random(int n) {
  limbs result(n);
  int style = rng() % 4;
  for (auto &l : result) {
    switch (style == 3 ? rng() % 3 : style) {
    case 0:
      l = rng();
      break;
    case 1:
      l = rng() % 2 ? max_limb : 0;
      break;
    default:
      l = rng() % 2 ? max_limb - rng() % 2 : rng() % 2;
    }
  }
  return result;
}

// Hand-picked values of a given size
std::vector<limbs> special_values(int n) {
  std::vector<limbs> result;
  result.push_back(limbs(n, 0));
  result.push_back(limbs(n, max_limb));
  result.push_back(limbs(n, 1));
  result.push_back(limbs(n, limb(1) << 63));

  limbs one(n, 0), top(n, 0), low_half(n, 0), high_half(n, 0), alternating(n, 0);
  one[0] = 1;
  top[n - 1] = limb(1) << 63;
  for (int i = 0; i < n; ++i) {
    (i < (n + 1) / 2 ? low_half : high_half)[i] = max_limb;
    alternating[i] = i % 2 ? max_limb : 0;
  }
  for (auto &v : {one, top, low_half, high_half, alternating})
    result.push_back(v);
  return result;
}

// Calculates x mod p, one bit at a time so that this does not depend on any of
// the functions being tested. p must be less than 2^63.
limb mod(const limbs &x, limb p) {
  limb r = 0;
  for (int i = int(x.size()) - 1; i >= 0; --i)
    for (int bit = 63; bit >= 0; --bit) {
      r = 2 * r + ((x[i] >> bit) & 1);
      if (r >= p)
        r -= p;
    }
  return r;
}

limb mul_mod(limb a, limb b, limb p) {
  limb r = 0;
  for (; b; b >>= 1) {
    if (b & 1)
      r = (r + a) % p;
    a = (a + a) % p;
  }
  return r;
}

limbs schoolbook(const limbs &a, const limbs &b) {
  limbs r(2 * a.size(), canary);
  schoolbook_mul(r.data(), a.data(), b.data(), a.size());
  return r;
}

// Also checks that the function stays within its output and its scratch space
limbs karatsuba(const limbs &a, const limbs &b, int threshold) {
  int n = a.size();
  int scratch_size = karatsuba_scratch_size(n, threshold);
  limbs r(2 * n + 1, canary), scratch(scratch_size + 1, canary);
  karatsuba_mul(r.data(), a.data(), b.data(), n, scratch.data(), threshold);
  assert(r.back() == canary);
  assert(scratch.back() == canary);
  r.pop_back();
  return r;
}

void test_mul_wide() {
  auto check = [](limb a, limb b) {
    // Calculate the answer using 32-bit arithmetic
    limb mask = 0xffffffff;
    limb a0 = a & mask, a1 = a >> 32, b0 = b & mask, b1 = b >> 32;
    limb mid1 = a1 * b0 + (a0 * b0 >> 32);
    limb mid2 = a0 * b1 + (mid1 & mask);
    limb high, low = mul_wide(a, b, high);
    assert(low == a * b);
    assert(high == a1 * b1 + (mid1 >> 32) + (mid2 >> 32));
  };
  for (limb a : {limb(0), limb(1), limb(1) << 32, limb(1) << 63, max_limb})
    for (limb b : {limb(0), limb(1), limb(1) << 32, limb(1) << 63, max_limb})
      check(a, b);
  for (int i = 0; i < 1000; ++i)
    check(rng(), rng());
}

void test_carries() {
  auto check_add = [](limb a, limb b, limb carry, limb sum, limb carry_out) {
    assert(add_carry(a, b, carry) == sum);
    assert(carry == carry_out);
  };
  check_add(1, 2, 0, 3, 0);
  check_add(1, 2, 1, 4, 0);
  check_add(max_limb, 0, 1, 0, 1);
  check_add(0, max_limb, 1, 0, 1);
  check_add(max_limb, 1, 0, 0, 1);
  check_add(max_limb, max_limb, 0, max_limb - 1, 1);
  check_add(max_limb, max_limb, 1, max_limb, 1);

  auto check_sub = [](limb a, limb b, limb borrow, limb diff, limb borrow_out) {
    assert(sub_borrow(a, b, borrow) == diff);
    assert(borrow == borrow_out);
  };
  check_sub(3, 2, 0, 1, 0);
  check_sub(3, 2, 1, 0, 0);
  check_sub(5, 5, 1, max_limb, 1);
  check_sub(0, 1, 0, max_limb, 1);
  check_sub(0, max_limb, 1, 0, 1);
  check_sub(max_limb, max_limb, 1, max_limb, 1);
  check_sub(max_limb, 0, 1, max_limb - 1, 0);
}

void test_add() {
  // The carry ripples past the end of the shorter number
  limbs r{max_limb, max_limb, max_limb, 7}, one{1};
  assert(limbs_add(r.data(), 4, one.data(), 1) == 0);
  assert((r == limbs{0, 0, 0, 8}));

  limbs s(3, max_limb);
  assert(limbs_add(s.data(), 3, one.data(), 1) == 1);
  assert(s == limbs(3, 0));
}

void test_abs_diff() {
  limbs a{0, 0, 1}, b{1, 0}, r(3);
  assert(!limbs_abs_diff(r.data(), a.data(), 3, b.data(), 2));
  assert((r == limbs{max_limb, max_limb, 0}));

  limbs c{1, 0, 0}, d{0, 1};
  assert(limbs_abs_diff(r.data(), c.data(), 3, d.data(), 2));
  assert((r == limbs{max_limb, 0, 0}));

  assert(!limbs_abs_diff(r.data(), a.data(), 3, a.data(), 3));
  assert(r == limbs(3, 0));

  // |a-b| + min(a,b) = max(a,b)
  for (int i = 0; i < 1000; ++i) {
    int n = 1 + rng() % 10;
    auto x = make_random(n), y = make_random(n);
    limbs diff(n);
    bool less = limbs_abs_diff(diff.data(), x.data(), n, y.data(), n);
    assert(less == std::lexicographical_compare(x.rbegin(), x.rend(),
                                                y.rbegin(), y.rend()));
    assert(limbs_add(diff.data(), n, (less ? x : y).data(), n) == 0);
    assert(diff == (less ? y : x));
  }
}

// Tests the quadratic algorithm, which is the reference for the other tests
void test_schoolbook() {
  // (B^n-1)^2 = B^2n - 2B^n + 1
  for (int n = 1; n < 50; ++n) {
    limbs a(n, max_limb), expected(2 * n, max_limb);
    std::fill(expected.begin(), expected.begin() + n, 0);
    expected[0] = 1;
    expected[n] = max_limb - 1;
    assert(schoolbook(a, a) == expected);
  }

  const limb p = (limb(1) << 61) - 1;
  for (int n = 1; n < 40; ++n) {
    auto a = make_random(n), b = make_random(n);
    assert(mod(schoolbook(a, b), p) == mul_mod(mod(a, p), mod(b, p), p));
  }
}

void test_karatsuba() {
  // Small thresholds test deep recursion, and all odd/even splits.
  for (int threshold : {2, 3, 5, karatsuba_threshold}) {
    for (int n = 1; n <= 70; ++n) {
      auto special = special_values(n);
      for (auto &a : special)
        for (auto &b : special)
          assert(karatsuba(a, b, threshold) == schoolbook(a, b));

      for (int i = 0; i < 50; ++i) {
        auto a = make_random(n), b = make_random(n);
        auto expected = schoolbook(a, b);
        assert(karatsuba(a, b, threshold) == expected);
        assert(karatsuba(b, a, threshold) == expected);
        assert(karatsuba(a, a, threshold) == schoolbook(a, a));
      }
    }
  }

  // Large numbers, checked independently of the quadratic algorithm
  const limb p = (limb(1) << 61) - 1;
  for (int n : {127, 128, 129, 255, 257, 500, 1000}) {
    auto a = make_random(n), b = make_random(n);
    auto product = karatsuba(a, b, karatsuba_threshold);
    assert(product == schoolbook(a, b));
    assert(mod(product, p) == mul_mod(mod(a, p), mod(b, p), p));
  }
}

void check_high_mul(const limbs &a, const limbs &b, int k) {
  int n = a.size();
  int scratch_size = karatsuba_scratch_size(k);
  limbs r(2 * n + 1, canary), scratch(scratch_size + 1, canary);
  high_mul(r.data(), a.data(), b.data(), n, k, scratch.data());
  assert(r.back() == canary);
  assert(scratch.back() == canary);

  // Check that 0 <= exact - r < n, ignoring the unspecified limbs
  auto exact = schoolbook(a, b);
  limbs error(n + 1);
  assert(!limbs_abs_diff(error.data(), exact.data() + n - 1, n + 1,
                         r.data() + n - 1, n + 1));
  assert(error[0] < limb(n));
  assert(std::all_of(error.begin() + 1, error.end(),
                     [](limb l) { return l == 0; }));
}

void test_high_mul() {
  // All possible sizes of the Karatsuba square
  for (int n = 1; n <= 40; ++n)
    for (int k = 0; k <= n; ++k) {
      limbs max(n, max_limb);
      check_high_mul(max, max, k);
      for (int i = 0; i < 5; ++i)
        check_high_mul(make_random(n), make_random(n), k);
    }

  // The sizes that are actually used
  for (int n = 1; n <= 130; ++n) {
    int k = high_mul_square_size(n);
    assert(k >= 0 && k <= n);
    for (auto &a : special_values(n))
      for (auto &b : special_values(n))
        check_high_mul(a, b, k);
    for (int i = 0; i < 20; ++i)
      check_high_mul(make_random(n), make_random(n), k);
  }
}

// Karatsuba is only used for large numbers
static_assert(karatsuba_scratch_size(karatsuba_threshold - 1) == 0);
static_assert(karatsuba_scratch_size(karatsuba_threshold) > 0);
static_assert(high_mul_square_size(high_mul_karatsuba_threshold - 1) == 0);
static_assert(high_mul_square_size(high_mul_karatsuba_threshold) >=
              karatsuba_threshold);

int main() {
  test_mul_wide();
  test_carries();
  test_add();
  test_abs_diff();
  test_schoolbook();
  test_karatsuba();
  test_high_mul();
  std::cout << "All limb tests passed\n";
}
