/*
    An orbit is an infinite sequence of complex numbers modelled as a C++
    forward iterator or random-access iterator.

    The first element of an orbit is 0, and the second is c.

    This contains the different ways of calculating orbits. doc/theory.md explains
    how they work:

    basic_orbit            z -> z^N + c, using any type of number
    stored_orbit           Remembers a basic_orbit, using a lower precision
    stored_bilinear_orbit  A stored_orbit that stops at its period, with a table
                           for skipping iterations
    perturbation_orbit     An orbit relative to a stored orbit
    orbit_derivative       The derivative of a perturbation_orbit

    iterate_until_escaped() calculates a whole perturbation_orbit.

    The current value of the orbit is given by operator*()
    The orbit is advanced using operator++().
    For random-access orbits, the value of an element is given by operator[].
*/

#pragma once
#include "bilinear_table.hpp"
#include "interior_detector.hpp"
#include "mandelbrot_calculation.hpp"
#include "mandelbrot_fwd.hpp"
#include <atomic>
#include <cassert>
#include <optional>
#include <vector>

namespace mandelbrot {

template <typename T>
concept IteratedOrbit = requires(T v) {
  *v;
  { *v } -> std::convertible_to<typename T::value_type>;
  ++v;
};

template <typename T>
concept RandomAccessOrbit = requires(T v, int i) {
  { v[i] } -> std::same_as<typename T::value_type>;
};

template <typename T>
concept Calculation =
    requires(T) { T::step(std::complex<double>(), std::complex<double>()); };

/*
  A basic_orbit iterates the escape sequence manually.
  Often this is used as a "reference orbit" for more advanced algorithms.

  complex - the type of the complex number
  Calculation - how to calculate the sequence
*/
template <complex T, Calculation C> class basic_orbit {
public:
  using value_type = T;
  using calculation = C;

  // The precision can be chosen at runtime. Otherwise it's ignored.
  static constexpr bool variable_precision =
      numbers::has_variable_precision<typename T::value_type> &&
      requires(T t) { C::step(t, t, 1); };

  basic_orbit(value_type c = value_type{}) : c{c}, z{} {}

  // Limits the calculation to this number of fractional bits, rounded up
  void set_precision(int bits) {
    if constexpr (variable_precision)
      parts = step_parts = parts_needed(c.real(), bits);
  }

  // Calculates the next values using fewer bits than this
  void reduce_precision(int bits) {
    if constexpr (variable_precision)
      step_parts = std::min(
          parts, parts_needed(c.real(),
                              (parts - 1) * T::value_type::part_bits - bits));
  }

  // The size of the numbers, or 0 if it can't be changed
  int get_parts() const { return parts; }


  const value_type &operator*() const { return z; }

  basic_orbit &operator++() {
    if constexpr (variable_precision)
      z = calculation::step(z, c, step_parts);
    else
      z = calculation::step(z, c);
    return *this;
  }

  value_type distance() const { return z-c; }

private:
  static constexpr int max_parts() {
    if constexpr (variable_precision)
      return T::value_type::parts;
    else
      return 0;
  }

  value_type c, z;
  int parts = max_parts();
  int step_parts = parts; // See reduce_precision()
};

template <Calculation C, complex T>
basic_orbit<T, C> make_basic_orbit(const T &c) {
  return {c};
}

/*
  The values of a stored orbit that are so close to 0 that they, or their norms,
  could underflow. There are very few of these, and they only matter in very deep
  views, where the distance between orbits can be even smaller.
*/
class small_orbit_values {
public:
  using value_type = std::complex<high_exponent_double>;

  template <complex C> static bool is_small(const C &z) {
    return numbers::norm(z) < typename C::value_type(1e-280);
  }

  // Must be called in order
  void push_back(int iteration, const value_type &z) {
    values.push_back({iteration, z});
  }

  // The value must exist
  const value_type &operator[](int iteration) const {
    auto i = std::lower_bound(
        values.begin(), values.end(), iteration,
        [](const auto &value, int n) { return value.first < n; });
    assert(i != values.end() && i->first == iteration);
    return i->second;
  }

private:
  std::vector<std::pair<int, value_type>> values;
};

/*
  The low-precision values of a stored_orbit.

  This doesn't depend on the type of the high-precision orbit, so algorithms that
  only read the values should use this type. Otherwise, they are compiled again
  for each precision, which is very slow.
*/
template <complex C, Calculation Calc> class stored_orbit_values {
public:
  using value_type = C;
  using calculation = Calc;

  value_type operator[](int n) const {
    assert(n >= 0 && n < values.size());
    return values.at(n);
  }

  // Only for values where small_orbit_values::is_small()
  const auto &small_value(int n) const { return small_values[n]; }

  auto size() const { return values.size(); }

  // The same as operator[], for loops that need to be fast
  const value_type *data() const { return values.data(); }

protected:
  std::vector<value_type> values;
  small_orbit_values small_values;
};

// The values of a stored_bilinear_orbit
template <complex C, Calculation Calc>
class bilinear_orbit_values : public stored_orbit_values<C, Calc> {
public:
  const bilinear_table &get_bilinear_table() const { return table; }

protected:
  bilinear_table table;

  void create_table(const std::atomic<bool> &stop) {
    if (!stop)
      table = bilinear_table::create<Calc::order>(this->values);
  }
};

template <complex C, IteratedOrbit Ref,
          typename Values = stored_orbit_values<C, typename Ref::calculation>>
class stored_orbit : public Values {
protected:
  using Values::small_values;
  using Values::values;

public:
  // Store up to max_iterations or until orbit has escaped
  // Note that `orbit` is a value type so is reset to the beginning
  stored_orbit(Ref orbit, int max_iterations, std::atomic<bool> &stop)
      : orbit(std::move(orbit)) {
    push_value();
    extend(max_iterations, stop);
  }

  // Continues the calculation up to a larger number of iterations.
  // Not threadsafe.
  void extend(int max_iterations, std::atomic<bool> &stop) {
    while (!stop && values.size() <= max_iterations && !escaped(values.back()))
      push_next();
  }

private:
  void push_value() {
    values.push_back(number_cast<C>(*orbit));
    if (small_orbit_values::is_small(values.back()))
      small_values.push_back(
          static_cast<int>(values.size()) - 1,
          number_cast<small_orbit_values::value_type>(*orbit));
  }

protected:
  // The last value that was stored
  Ref orbit;

  void push_next() {
    ++orbit;
    push_value();
  }
};

template <complex C, IteratedOrbit Ref>
stored_orbit<C, Ref> make_stored_orbit(const Ref &r, int max_iterations,
                                       std::atomic<bool> &stop) {
  return {r, max_iterations, stop};
}

/*
  A stored orbit, together with a table for skipping iterations of the orbits
  relative to it. See bilinear_table.hpp.
*/
template <complex C, IteratedOrbit Ref>
class stored_bilinear_orbit
    : public stored_orbit<
          C, Ref, bilinear_orbit_values<C, typename Ref::calculation>> {
public:
  // Everything except for the high-precision orbit
  using values_type = bilinear_orbit_values<C, typename Ref::calculation>;

  using real = high_exponent_double;

private:
  using base = stored_orbit<C, Ref, values_type>;
  using small_type = small_orbit_values::value_type;

public:
  stored_bilinear_orbit(Ref orbit, int max_iterations, std::atomic<bool> &stop)
      : base(std::move(orbit), max_iterations, stop) {
    this->create_table(stop);
  }

  // Stops early if the orbit reaches its period, see is_period().
  stored_bilinear_orbit(Ref orbit, int max_iterations, const real &radius,
                        std::atomic<bool> &stop)
      : base(std::move(orbit), 0, stop) {
    extend(max_iterations, radius, stop);
  }

  // Continues the calculation up to a larger number of iterations, or a smaller
  // radius. Only for orbits that were constructed using a radius.
  // Not threadsafe.
  void extend(int max_iterations, const real &radius, std::atomic<bool> &stop) {
    while (!stop && this->values.size() <= max_iterations &&
           !escaped(this->values.back()) && !is_period(radius)) {
      constexpr int order = Ref::calculation::order;
      derivative = numbers::normalize(small_type{real(order), real(0)} *
                                          numbers::pow<order - 1>(last_value()) *
                                          derivative +
                                      small_type{real(1), real(0)});
      reduce_precision();
      this->push_next();
    }
    this->create_table(stop);
  }

  /*
    Whether the orbit ends at its period, as seen from a view with this radius.
    This means that it has returned so close to 0 that the orbits of some points
    in (or near) the view pass through 0 at the same time.

    There is no need to go any further. Other orbits go back to the start of the
    reference when they reach the end of it, which is always valid, but loses
    precision if they are much closer to the reference than to 0. Here, they are
    about as far from the reference as it is from 0.
  */
  bool is_period(const real &radius) const {
    // The square of a small double would underflow
    const real r = numbers::normalize(radius);
    return numbers::norm(last_value()) <
           real(4) * r * r * numbers::norm(derivative);
  }

private:
  // How much the last value changes with c
  small_type derivative{};

  // An error e in one of the values has the same effect on the rest of the orbit
  // as moving c by e/derivative. The derivative increases until it's about
  // 1/radius, so most values don't need to be as precise as c.
  void reduce_precision() {
    if constexpr (requires { this->orbit.reduce_precision(0); })
      this->orbit.reduce_precision(
          std::max({0, int(numbers::normalize(derivative.real()).exponent()),
                    int(numbers::normalize(derivative.imag()).exponent())}));
  }

  small_type last_value() const {
    const auto &z = this->values.back();
    return small_orbit_values::is_small(z)
               ? this->small_value(static_cast<int>(this->values.size()) - 1)
               : number_cast<small_type>(z);
  }
};

// An orbit that's relative to another reference orbit, so can be computed
// using a low-precision complex number. ReferenceOrbit must be a
// random-access orbit (supporting [])
template <complex C, complex DeltaType, RandomAccessOrbit ReferenceOrbit>
class perturbation_orbit {
public:
  using value_type = C;
  using calculation = typename ReferenceOrbit::calculation;
  using delta_type = DeltaType;
  using epsilon_type = delta_type;

  // Must be assigned before it's used
  perturbation_orbit() = default;

  perturbation_orbit(const ReferenceOrbit &ref, delta_type delta)
      : perturbation_orbit(ref, delta, 0, 0, {}) {}

  perturbation_orbit(const ReferenceOrbit &ref, delta_type delta,
                     int starting_iteration, int start_j,
                     epsilon_type starting_epsilon)
      : n{starting_iteration}, j{start_j}, delta(delta),
        epsilon{starting_epsilon}, reference{&ref} {
    if (j == ref.size() - 1) {
      epsilon = (*reference)[j] + number_cast<value_type>(epsilon);
      j = 0;
    }
  }

  // The same orbit at the same iteration, but using a different type for delta
  // and epsilon.
  template <complex D>
  perturbation_orbit<C, D, ReferenceOrbit> with_delta_type() const {
    return {*reference, number_cast<D>(delta), n, j, number_cast<D>(epsilon)};
  }

  int iteration() const { return n; }

  value_type operator*() const {
    assert(j >= 0 && j < reference->size());
    return (*reference)[j] + number_cast<value_type>(epsilon);
  }

  // The value of the orbit, for when it could be too close to 0 for value_type
  epsilon_type small_value() const {
    const auto z = (*reference)[j];
    if constexpr (extended)
      if (small_orbit_values::is_small(z))
        return number_cast<epsilon_type>(reference->small_value(j)) + epsilon;
    return number_cast<epsilon_type>(z) + epsilon;
  }

  perturbation_orbit &operator++() {

    const auto z = (*reference)[j];
    if (extended && small_orbit_values::is_small(z)) {
      if constexpr (extended)
        epsilon = calculation::step_epsilon(
            number_cast<epsilon_type>(reference->small_value(j)), epsilon,
            delta);
    } else
      epsilon = calculation::step_epsilon(z, epsilon, delta);
    epsilon = numbers::normalize(epsilon);
    n++;
    j++;
    maybe_reset_reference();
    return *this;
  }

  // Skips `length` iterations using a step from the current position
  void skip(const bilinear_step &step, int length) {
    if constexpr (std::same_as<epsilon_type, std::complex<double>>)
      epsilon = numbers::mul(step.A, epsilon) + numbers::mul(step.B, delta);
    else
      epsilon =
          numbers::normalize(number_cast<epsilon_type>(step.A) * epsilon +
                             number_cast<epsilon_type>(step.B) * delta);
    n += length;
    j += length;
    maybe_reset_reference();
  }

  int reference_iteration() const { return j; }
  const delta_type &get_delta() const { return delta; }

  // Moves to the position of `other`, which must be the same orbit using a
  // different delta type.
  template <complex D>
  void advance_to(const perturbation_orbit<C, D, ReferenceOrbit> &other) {
    n = other.n;
    j = other.j;
    // The cast from double leaves a tiny mantissa, whose products can underflow
    epsilon = numbers::normalize(number_cast<epsilon_type>(other.epsilon));
  }

private:
  template <complex, complex, RandomAccessOrbit>
  friend class perturbation_orbit;

  // Whether epsilon can be too small for value_type
  static constexpr bool extended =
      !std::same_as<epsilon_type, value_type> &&
      requires(const ReferenceOrbit &r) { r.small_value(0); };

  bool is_closer_to_0(const epsilon_type &z) const {
    if constexpr (std::same_as<epsilon_type, std::complex<double>>)
      return std::abs(z) < std::abs(epsilon);
    else
      return numbers::norm(z) < numbers::norm(epsilon);
  }

  void maybe_reset_reference() {
    assert(j >= 0 && j < reference->size());
    auto z = **this;
    if (small_orbit_values::is_small(z)) {
      // The norms could underflow
      const auto small = small_value();
      if (j == reference->size() - 1 || is_closer_to_0(small)) {
        epsilon = numbers::normalize(small);
        j = 0;
      }
      return;
    }
    if (j == (*reference).size() - 1 || escaped((*reference)[j]) ||
        numbers::norm(z) < numbers::norm(number_cast<value_type>(epsilon))) {
      // Either we have reached the end of the reference orbit, or z is closer to 0
      // than to the reference. Go back to the start of the reference, which is 0, so
      // epsilon is the whole of z. See "Rebasing" in doc/theory.md.
      epsilon = z;
      j = 0;
    }
  }

  int n; // The iteration of this orbit
  int j; // The iteration of the reference orbit
  delta_type delta; // The distance from the reference orbit's value of c

public:
  // The distance from the reference orbit. Only change this using the functions
  // above. It's public because iterate_until_escaped() depends on its size.
  epsilon_type epsilon;
  const ReferenceOrbit *reference = 0;
};

template <complex C, complex DeltaType, RandomAccessOrbit ReferenceOrbit>
perturbation_orbit<C, DeltaType, ReferenceOrbit>
make_perturbation_orbit(const ReferenceOrbit &ref, DeltaType delta) {
  return {ref, delta};
}

/*
  The derivative of an orbit with respect to its position, for finding the slope
  of the image at a point. This is updated together with a perturbation_orbit.

  It's multiplied by the size of a pixel from the beginning, because otherwise it
  would overflow in deep views. This makes it roughly the distance between the
  orbits of neighbouring pixels, so like epsilon, it can start off tiny.
  Resetting the reference of the orbit doesn't affect it.
*/
template <complex T> class orbit_derivative {
public:
  using real_type = typename T::value_type;

  explicit orbit_derivative(const real_type &pixel_size, const T &value = {})
      : pixel{pixel_size}, value{value} {}

  const T &operator*() const { return value; }

  // Call this before advancing `orbit` by one iteration
  template <typename Orbit> void step(const Orbit &orbit) {
    constexpr int order = Orbit::calculation::order;
    if constexpr (std::same_as<T, std::complex<double>>)
      value = numbers::mul(
          double(order) * numbers::pow<order - 1>(number_cast<T>(*orbit)),
          value);
    else
      value = T{real_type(order), real_type(0)} *
              numbers::pow<order - 1>(number_cast<T>(orbit.small_value())) *
              value;
    value = numbers::normalize(value + T{pixel, real_type(0)});
  }

  void skip(const bilinear_step &step) {
    if constexpr (std::same_as<T, std::complex<double>>)
      value = numbers::mul(step.A, value) + pixel * step.B;
    else
      value = numbers::normalize(number_cast<T>(step.A) * value +
                                 number_cast<T>(step.B) *
                                     T{pixel, real_type(0)});
  }

  template <complex D> orbit_derivative<D> with_type() const {
    orbit_derivative<D> result(
        numbers::number_cast<typename D::value_type>(pixel));
    result.value = number_cast<D>(value);
    return result;
  }

  // Gets the value of `other`, but keeps the pixel size because that could have
  // underflowed
  template <complex D> void advance_to(const orbit_derivative<D> &other) {
    value = numbers::normalize(number_cast<T>(*other));
  }

private:
  template <complex> friend class orbit_derivative;
  real_type pixel;
  T value{};
};

// For when the derivative isn't needed
struct no_derivative {
  void step(const auto &) {}
  void skip(const bilinear_step &) {}
  template <complex> no_derivative with_type() const { return {}; }
  void advance_to(no_derivative) {}
};

/*
  Advances an orbit and its derivative by one or more iterations, for
  iterate_until_escaped(). `delta` is an upper bound on |delta|.

  This is always inlined, because otherwise the orbit is stored in memory and
  loaded again on every iteration, which takes twice as long.
*/
template <typename C, typename Orbit, typename Derivative, typename Detector>
[[gnu::always_inline]] inline void
advance_orbit(Orbit &orbit, Derivative &derivative, Detector &detector,
              const bilinear_table *table, double delta, int max_iterations,
              long *skipped) {
  int length;
  if (table)
    if (auto *step = table->lookup(
            orbit.reference_iteration(),
            magnitude_bound(number_cast<C>(orbit.epsilon)), delta,
            max_iterations - orbit.iteration(), length)) {
      derivative.skip(*step);
      orbit.skip(*step, length);
      detector.iterations_skipped(length - 1);
      if (skipped)
        *skipped += length - 1;
      return;
    }
  derivative.step(orbit);
  ++orbit;
}

/*
  Advances `z` until its norm exceeds `max_norm`, returning true, or until it
  reaches `max_iterations`, returning false. Also returns false as soon as we can
  prove that `z` will never escape. `z` is only guaranteed to be up to date if it
  returns true.

  If DeltaType has an extended exponent, then it's only needed while epsilon is
  tiny. Most iterations have a much larger epsilon, so are calculated using C.

  `table` is optional, and is used to skip iterations. It must be for the
  reference orbit of `z`. Adds the number of iterations that were skipped to
  `skipped`.

  `derivative` is updated together with `z`.
*/
template <complex C, complex DeltaType, RandomAccessOrbit ReferenceOrbit,
          typename Derivative = no_derivative>
bool iterate_until_escaped(perturbation_orbit<C, DeltaType, ReferenceOrbit> &z,
                           int max_iterations,
                           typename C::value_type max_norm,
                           const bilinear_table *table = nullptr,
                           long *skipped = nullptr,
                           Derivative &&derivative = {}) {
  using calculation = typename ReferenceOrbit::calculation;

  if (table && table->empty())
    table = nullptr;

  if constexpr (std::is_same_v<C, std::complex<double>> &&
                !std::is_same_v<C, DeltaType>) {
    // Well above the smallest double (2^-1022), so that anything that underflows
    // is insignificant. The gap avoids switching back and forth.
    constexpr int min_exponent = -800;
    constexpr double min_epsilon = 0x1p-850;

    auto is_large = [](const auto &x) {
      return x.mantissa() != 0 && x.exponent() > min_exponent;
    };

    interior_detector<calculation::order> detector(z.iteration(),
                                                    max_iterations);

    // This can underflow, but only if it's too small to matter
    const double delta = magnitude_bound(number_cast<C>(z.get_delta()));

    while (numbers::norm(*z) <= max_norm) {
      if (z.iteration() >= max_iterations)
        return false;

      if (is_large(z.epsilon.real()) || is_large(z.epsilon.imag())) {
        auto fast = z.template with_delta_type<C>();
        auto fast_derivative = derivative.template with_type<C>();
        for (double norm; (norm = numbers::norm(*fast)) <= max_norm;) {
          if (fast.iteration() >= detector.window_end() &&
              !detector.next_window(fast.iteration()))
            return false;
          // Passes a copy, so that `fast` can be kept in registers
          if (detector.is_candidate(norm) &&
              detector.is_interior(auto(fast), norm))
            return false;
          auto previous = fast;
          auto previous_derivative = fast_derivative;
          advance_orbit<C>(fast, fast_derivative, detector, table, delta,
                           max_iterations, skipped);
          if (std::abs(fast.epsilon.real()) + std::abs(fast.epsilon.imag()) <
              min_epsilon) {
            // This could have underflowed, so repeat this step using DeltaType
            fast = previous;
            fast_derivative = previous_derivative;
            break;
          }
        }

        // `delta` can underflow in `fast`, so keep the original
        z.advance_to(fast);
        derivative.advance_to(fast_derivative);
        if (numbers::norm(*z) > max_norm)
          return true;
      }
      advance_orbit<C>(z, derivative, detector, table, delta, max_iterations,
                       skipped);
    }
  } else if constexpr (std::is_same_v<C, std::complex<double>>) {
    interior_detector<calculation::order> detector(z.iteration(),
                                                    max_iterations);
    // Use a local copy so that it can be kept in registers. The detector needs its
    // own copy.
    auto local = z;
    auto local_derivative = derivative;
    const double delta = magnitude_bound(local.get_delta());
    for (double norm; (norm = numbers::norm(*local)) <= max_norm;) {
      if (local.iteration() >= detector.window_end() &&
          !detector.next_window(local.iteration()))
        return false;
      if (detector.is_candidate(norm) &&
          detector.is_interior(auto(local), norm))
        return false;
      advance_orbit<C>(local, local_derivative, detector, table, delta,
                       max_iterations, skipped);
    }
    z = local;
    derivative = local_derivative;
  } else {
    auto local = z;
    while (numbers::norm(*local) <= max_norm) {
      if (local.iteration() >= max_iterations)
        return false;
      derivative.step(local);
      ++local;
    }
    z = local;
  }
  return true;
}

} // namespace mandelbrot
