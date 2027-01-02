# Architecture

This page is for people who want to use or change the code. It describes the main
parts of the library, how they work together to draw an image, and the rules for using
threads. For why the algorithms work, see the [theory](theory.md).

## Layers

Each layer is built on the ones below it. (A few simple types are shared by several layers:
`view_coords`, `plane`, and those in `fractal_calculation.hpp`.)

```mermaid
flowchart TD
    App["Your application"] --> AR
    AR["<b>Application interface</b><br>AnimatedRenderer, Registry, shader"] --> V
    V["<b>Rendering</b><br>view_animation, view, calculation_pixmap"] --> F
    F["<b>Fractals</b><br>fractal, fractal_calculation, mandelbrot.cpp"] --> O
    O["<b>Orbits</b><br>orbit_manager, orbit_tree, perturbation_orbit, bilinear_table"] --> N
    N["<b>Numbers</b><br>high_precision_real, high_exponent_real, complex_number"]
```

You can use any of these on their own. For example,
[tutorial.cpp](../test/tutorial.cpp) calculates points and orbits without a view.

There are three namespaces: `numbers`, `mandelbrot` (orbits) and `fractals` (everything
else). Orbits and numbers are templates, mostly in headers. Headers are in
[include](../include), and implementations are in [src](../src).

## What happens when an image is drawn

1. The application calls `AnimatedRenderer::set_coords()`, or a function that moves the
   view. This reaches `view::start_calculating()`, which starts a background thread.
2. `fractal_calculation_factory::create()` chooses the number types. Each Mandelbrot
   set is compiled for 11 precisions. The first one that is
   [precise enough](theory.md#the-precision-of-the-reference) is used, see
   [make_fractal.hpp](../include/make_fractal.hpp).
3. `fractal_calculation::initialize()` prepares the image. For the Mandelbrot sets,
   `orbit_manager` calculates a reference orbit and its `bilinear_table`, or reuses the
   previous one.
4. `calculation_pixmap` calculates the pixels that aren't known yet, in one of two
   ways:
   - in tiles, using the [orbit tree](orbit_tree.md), which is the default, or
   - in layers of increasing resolution, one point at a time.
5. As parts of the image are finished, `view_listener::values_changed()` is called. The
   application then redraws, using `AnimatedRenderer::get_colours()`, which converts
   depths and slopes to colours using a `shader`.
6. `view_listener::calculation_finished()` is called at the end, including if the
   calculation was interrupted. `AnimatedRenderer` uses the depths that were found to
   adjust the colours, and the maximum iterations of the next image.

Moving the view interrupts the current calculation. The old pixels are moved to their
new places, and are displayed until they have been calculated again. Each pixel has an
`error`, and only pixels with an error of 0 are kept.

## Main files and classes

### Application interface

| File | Contents |
|---|---|
| [animated_renderer.hpp](../include/animated_renderer.hpp) | `AnimatedRenderer`, which has everything needed by an application except for its user interface |
| [registry.hpp](../include/registry.hpp) | `Registry`, the list of fractals |
| [shader.hpp](../include/shader.hpp), [gradient_stack.hpp](../include/gradient_stack.hpp) | `shader`, which chooses the colour of each pixel, and the gradients it uses at different depths |
| [view_parameters.hpp](../include/view_parameters.hpp) | `view_parameters`, a bookmark: position, fractal and colours, as text |
| [displayed_orbit.hpp](../include/displayed_orbit.hpp) | `calculate_orbit()`, for drawing the orbit of a point |
| [shallow_clone.hpp](../include/shallow_clone.hpp) | `find_shallow_clone()`, see [shallow clones](shallow_clones.md) |
| [rotational_center.hpp](../include/rotational_center.hpp) | `find_rotational_center()` and `find_minibrot()`, see [symmetry](symmetry.md) |
| [reference_orbit.hpp](../include/reference_orbit.hpp) | `reference_orbit`, from an image, which makes those functions faster |

### Rendering

| File | Contents |
|---|---|
| [view.hpp](../include/view.hpp) | `view`, an image that's calculated in the background, with an animation for zooming |
| [view_animation.hpp](../include/view_animation.hpp) | `view_animation`, which zooms continuously by running one animation after another |
| [random_navigator.hpp](../include/random_navigator.hpp) | `random_navigator`, which chooses where to zoom next when exploring automatically |
| [view_listener.hpp](../include/view_listener.hpp) | `view_listener`, the interface for notifications |
| [view_coords.hpp](../include/view_coords.hpp), [plane.hpp](../include/plane.hpp) | `view_coords`, the position, radius and rotation of a view, and `plane`, which maps pixels to points |
| [calculation_pixmap.hpp](../include/calculation_pixmap.hpp), [rendering_sequence.hpp](../include/rendering_sequence.hpp) | `calculation_pixmap`, which calculates every pixel, and the order of the pixels |
| [view_pixmap.hpp](../include/view_pixmap.hpp) | `view_pixmap`, the depth, slope and error of each pixel, and functions to move them |

### Fractals

| File | Contents |
|---|---|
| [fractal.hpp](../include/fractal.hpp), [fractal_calculation.hpp](../include/fractal_calculation.hpp) | The interfaces `fractal`, `fractal_calculation_factory` and `fractal_calculation` |
| [make_fractal.hpp](../include/make_fractal.hpp), [generate_fractal.hpp](../include/generate_fractal.hpp) | Creates a `fractal` from implementations at different precisions |
| [mandelbrot.hpp](../include/mandelbrot.hpp), [mandelbrot.cpp](../src/mandelbrot.cpp) | The Mandelbrot sets of powers 2 to 7 |

### Orbits

| File | Contents |
|---|---|
| [mandelbrot_calculation.hpp](../include/mandelbrot_calculation.hpp) | `mandelbrot_calculation`, one iteration of an orbit, a perturbation or a derivative |
| [orbit.hpp](../include/orbit.hpp) | `basic_orbit`, `stored_bilinear_orbit`, `perturbation_orbit`, `orbit_derivative`, and `iterate_until_escaped()` which calculates a point |
| [orbit_manager.hpp](../include/orbit_manager.hpp) | `orbit_manager`, which chooses when to calculate a new reference orbit |
| [bilinear_table.hpp](../include/bilinear_table.hpp) | `bilinear_table`, the steps of [bilinear approximation](bilinear.md) |
| [orbit_tree.hpp](../include/orbit_tree.hpp) | `orbit_tree`, which calculates an image in tiles |
| [pixel_batch.hpp](../include/pixel_batch.hpp), [pixel_batch.cpp](../src/pixel_batch.cpp) | `pixel_batch`, which calculates individual pixels using SIMD |
| [interior_detector.hpp](../include/interior_detector.hpp) | `interior_detector`, which proves that points are in the set |
| [flush_denormals.hpp](../include/flush_denormals.hpp) | `flush_denormals`, which avoids very slow arithmetic on tiny numbers |

### Numbers

| File | Contents |
|---|---|
| [real_number.hpp](../include/numbers/real_number.hpp) | `real_number`, which selects a type from its precision and range |
| [complex_number.hpp](../include/numbers/complex_number.hpp) | Arithmetic for `std::complex` of any of these types |
| [high_precision_real.hpp](../include/numbers/high_precision_real.hpp), [limb_arithmetic.hpp](../include/numbers/limb_arithmetic.hpp) | `high_precision_real`, a fixed-point number of any size, and Karatsuba multiplication |
| [high_exponent_real.hpp](../include/numbers/high_exponent_real.hpp) | `high_exponent_real`, a `double` with a 32-bit exponent |
| [number_traits.hpp](../include/numbers/number_traits.hpp), [number_cast.hpp](../include/numbers/number_cast.hpp) | Concepts, and conversions between types |
| [radius.hpp](../include/numbers/radius.hpp) | `radius`, the approximate size of a view |

### Types used by the Mandelbrot sets

| Use | Type | Why |
|---|---|---|
| Positions, and the reference orbit while it's being calculated | `high_precision_real`, or `double` if that's enough | The position needs as many digits as the view is deep |
| The stored reference orbit, and values of orbits | `double` | See [Theorem 3](theory.md#rebasing) |
| $\delta$ and $\varepsilon$ | `double`, or `high_exponent_real` in deep views | They can be too small for a `double` |

## Threads

| Thread | Started by | Purpose |
|---|---|---|
| Calculation | `view::start_calculating()` | One per calculation. Calls the listener. |
| Workers | `calculation_pixmap`, `orbit_tree` | Calculate the pixels of one image. See `set_threading()`. |
| Animation | `view::animate_to()` | Draws the frames of one zoom. Calls the listener. |
| Animation loop | `view_animation` | Starts the next step of a continuous zoom |
| Reference orbits | `orbit_manager` | Calculates a better reference orbit for the next view |

Rules for applications:

- Call the functions of `AnimatedRenderer` and `view` from a single thread, normally
  the thread of the user interface. `get_progress()` can be called from any thread.
- Listeners are called on background threads, so they should send a message to the
  thread of the user interface, and return quickly.
- A listener must not do anything that stops the calculation, because it would wait for
  itself.
- `get_colours()` can draw different rows on different threads at the same time.

Rules inside the library:

- **Stopping.** Anything slow takes a `std::atomic<bool> &stop`, and returns soon after
  it's set. The result is then incomplete, and must not be used. To change anything that
  a calculation uses, stop it first.
- `view::mutex` protects the metrics and the image on display. It can be held for a
  long time while copying an image, so `get_progress()` uses atomics instead, and
  `get_reference_orbit()` has its own mutex. A `reference_orbit` never changes, so
  doesn't need protecting.
- `view_animation` has a mutex for its current mode and for moving the view, another for
  its destination that the listener can also use, and `AnimatedRenderer` has one for
  its colours.
- `fractal_calculation::calculate()` is called from many threads at once, so it can't
  change anything that isn't atomic.

## Adding a fractal

1. Write a class that inherits from `fractal_calculation`. [circle.cpp](../test/circle.cpp)
   is a complete example.
2. Create a `fractal` from it using `make_fractal()`, with a list of types in order of
   increasing precision.
3. Add it to [register_fractals.cpp](../src/register_fractals.cpp).

Only `calculate()` and `initialize()` are essential. Shadows look better if you also
implement `calculate_slope()`.

Bookmarks contain the name of the fractal. If you rename one, the old name must still
work, see `lookup()` in [registry.cpp](../src/registry.cpp).

## Tests

The tests are ordinary programs in [test](../test) that use `assert`.

| Area | Tests |
|---|---|
| Numbers | `arithmetic_tests`, `high_precision_tests`, `limb_tests`, `parser_tests` |
| Orbits | `tests`, `orbit_tests`, `orbit_manager_tests`, `bilinear_tests` |
| Accuracy compared with full precision | `accuracy_tests`, `deep_tests`, `slope_tests` |
| Orbit tree | `orbit_tree_tests` |
| Views and animations | `view_tests`, `navigation_tests`, `rotation_tests`, `aspect_tests`, `random_navigator_tests` |
| Symmetry and clones | `center_tests`, `clone_tests` |
| Speed (run these by hand) | `bench`, `bench_bookmarks`, `bench_orbit_tree`, `bench_multiply`, `bench_navigation` |
