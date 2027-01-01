# References

These are the sources of the algorithms in this library, and others that were useful when
reviewing them. Each has a summary, and a note of how it's used here. The references for
shallow clones are in [their own article](shallow_clones.md#references).

This list was written by Claude (Claude Opus 5.6, Anthropic) in December 2026. Unless stated
otherwise, Claude read the source directly, though sometimes with the help of a summarising
tool. Please update it when an algorithm is added, changed or removed, including whether
and how each source is used.

## Perturbation and rebasing

### Zhuoran, "Another solution to perturbation glitches" (2021)

[fractalforums.org](https://fractalforums.org/fractal-mathematics-and-new-theories/28/another-solution-to-perturbation-glitches/4360). *Not read directly, because the site was unavailable. Described from the other sources.*

Introduced *rebasing*: when an orbit gets closer to 0 than to its reference orbit, go back to the start of the reference orbit. This avoids glitches, instead of detecting and repairing them.

**Used:** `perturbation_orbit` in [orbit.hpp](../include/orbit.hpp). There is a proof in [the theory](theory.md#rebasing).

### Phil Thompson, "Perturbation Theory and the Mandelbrot set" (2022)

[philthompson.me](https://philthompson.me/2022/Perturbation-Theory-and-the-Mandelbrot-set.html)

An introduction to perturbation, with pseudocode for rebasing, and numbers with a separate exponent for very deep views.

**Used:** for rebasing in `perturbation_orbit`, in [orbit.hpp](../include/orbit.hpp). [high_exponent_real.hpp](../include/numbers/high_exponent_real.hpp) is a similar number type.

### K. I. Martin, "Superfractalthing Maths"

[sft_maths.pdf](http://www.science.eclipse.co.uk/sft_maths.pdf). *Not read directly. Described from Wikipedia.*

Introduced perturbation and series approximation for drawing the Mandelbrot set.

**Used:** perturbation. Our formulae for other powers are a generalisation of the original.
**Not used:** one series for the whole image, which was
[replaced](performance.md#replacing-the-taylor-series).

### Wikipedia, "Plotting algorithms for the Mandelbrot set"

[en.wikipedia.org](https://en.wikipedia.org/wiki/Plotting_algorithms_for_the_Mandelbrot_set)

Covers most of the basic algorithms, including smooth colouring, distance estimates, border tracing, perturbation, and K. I. Martin's series approximation.

**Used:** perturbation, which we generalised to higher powers in
[mandelbrot_calculation.hpp](../include/mandelbrot_calculation.hpp). **Not used:** border tracing. For distance estimates, see [below](#distance-estimates).

## Bilinear approximation (BLA)

BLA replaces many iterations by one linear step. We use it in [bilinear_table.hpp](../include/bilinear_table.hpp) to draw Mandelbrot sets of all powers.

### Claude Heiland-Allen, "Deep zoom theory and practice (again)" (2022)

[mathr.co.uk](https://mathr.co.uk/blog/2022-02-21_deep_zoom_theory_and_practice_again.html)

Gives formulae for a single step, for merging two steps, and for the distance at which steps are valid. Describes the table, where each level has half as many steps that are twice as long. It also covers rebasing, the Burning Ship and hybrid fractals. (The author is a person, unrelated to the Claude that wrote this article.)

**Used:** the merging formulae and the structure of the table.

### Imagina, sample algorithms

[github.com/ImaginaFractal/Algorithms](https://github.com/ImaginaFractal/Algorithms) (GPL-3.0)

Short implementations of perturbation, reference orbit compression, and three kinds of linear approximation. `MipLA` is the table described above. `HarmonicLLA` and `HarmonicMLA` divide the orbit at its near-periods instead of at powers of 2. The reference orbit stops when `2.radius.|dz/dc| > |z|`, which is its period as seen from this view.

**Used:** the idea in `MipLA` of storing separate limits for epsilon and delta, so that a table can be reused in another view. Also stopping at the period, in `stored_bilinear_orbit` in [orbit.hpp](../include/orbit.hpp). See [the measurements](performance.md#reference-orbits). The code was written independently. **Not used:** its tolerance of 2^-24, see [the measurements](performance.md#the-tolerance-of-bilinear-approximation); the harmonic methods; and compression.

### Phil Thompson, "Faster Mandelbrot Set Rendering with BLA" (2023)

[philthompson.me](https://philthompson.me/2023/Faster-Mandelbrot-Set-Rendering-with-BLA-Bivariate-Linear-Approximation.html)

Compares BLA with series approximation. BLA was between 1.5 and 36 times faster in four locations, but slower in another. Finds that the tolerance matters, and chooses it automatically by comparing test points with plain perturbation.

**Used:** as evidence that BLA was worth trying, and that its tolerance needed to be measured.

### Robert Munafo, "Bivariate Linear Approximation" (2023)

[mrob.com](https://mrob.com/pub/muency/bivariatelinearapproximati.html)

An encyclopedia entry which defines BLA and its coefficients, and explains how it relates to series approximation and rebasing. Suggests that it's most useful for iteration limits in the millions.

**Used:** background only.

### Fractalshades, "Mathematical background"

[gbillotey.github.io](https://gbillotey.github.io/Fractalshades-doc/math.html)

The mathematics behind a Python renderer: perturbation, BLA as a binary tree, and finding minibrots using ball arithmetic followed by Newton's method.

**Used:** background only. [rotational_center.cpp](../src/rotational_center.cpp) finds minibrots in a similar way.

### Desarso, mandelbrot-webgpu

[github.com/Desarso/mandelbrot-webgpu](https://github.com/Desarso/mandelbrot-webgpu) (GPL-3.0)

A renderer for web browsers, which calculates reference orbits on the GPU. Extends BLA to second order. Its author measured orbit compression and rejected it, because the memory saved wasn't worth having.

**Not used.** Second order steps could be longer for the same accuracy, so might be worth trying.

## The orbit tree

### Hastings Greer, "Rendering the Mandelbrot Set"

[hgreer.com](https://www.hgreer.com/Mandelbrot/index.html), with source code in [mandeljs](https://github.com/HastingsGreer/mandeljs) (MIT) and [julia_mandelbrot](https://github.com/HastingsGreer/julia_mandelbrot) (no licence). *Found on 30th December 2026, after the orbit tree was implemented.*

The article describes the main idea of the orbit tree: approximate a square using a series, and when that becomes inaccurate, split it into four and translate the series to the center of each part. The code gets this far:

- **`julia_mandelbrot` implements splitting, but only at `double` precision.** This is in `series_notebook.jl` (June 2021) and `series_jan2020.jl` (added in January 2022). They iterate the value of the orbit itself, with 3 more terms, and split all the way down to single pixels. There is no reference orbit, so they can't zoom deeper than a `double` allows.
- **Splitting with perturbation was started but not finished.** The article derives the equations for iterating a tile relative to a reference orbit. In `series_2_notebook.jl` (June 2021), the new function uses an undefined variable, and is still called with the old arguments, so it can't run.
- **`mandeljs` doesn't split.** It's a deep zoom viewer using WebGL (2022 to 2025). It calculates one series for the whole image, on the CPU, which gives every pixel the same starting iteration. The shader then iterates each pixel using perturbation and rebasing. It has no BLA. To zoom deeper than a 32-bit `float` allows, it stores exponents separately.

| | `julia_mandelbrot` | `mandeljs` | Orbit tree |
|---|---|---|---|
| Splits, and translates the series | Yes | No | Yes |
| Perturbation and rebasing | No | Yes | Yes |
| Terms, without the constant | 3 | 2, and a third to check them | 16 |
| Accurate if the last terms are at most | 1/1000 of the value | 1/1000 of the previous term | 2^-40 of the series |
| Stops before points escape | No | No | Yes |
| Finishes pixels | From tiles of 1 pixel | From the whole image | From tiles of up to 64 pixels, or 1024 if points could escape |
| BLA, and detecting the inside of the set | No | No | Yes |

Claude ported the splitting in `series_notebook.jl` to Python, and it does draw the Mandelbrot set. In three 128x128 views, the median escape iteration was 2 to 3 too high, which is expected because it iterates 4 at a time, but 6% to 18% of the pixels that escape were wrong by more than 8 iterations.

**Not used:** the orbit tree was written without this source. However, splitting a tile and translating its series was published here first, so shouldn't be described as new. What we haven't found elsewhere is a finished version that combines it with perturbation, rebasing and BLA, although we haven't searched thoroughly.

## Other renderers

### FractalShark

[github.com/mattsaccount364/FractalShark](https://github.com/mattsaccount364/FractalShark) (GPL-3.0)

A renderer for Nvidia GPUs. Implements linear approximation, reference orbit compression, a pair of `float`s with a shared exponent, and high precision multiplication on the GPU using number-theoretic transforms.

**Not used.** It's the best guide to what a GPU version would involve. Transforms are only useful at a far higher precision than our maximum of 33,344 bits, where we use Karatsuba multiplication ([limb_arithmetic.hpp](../include/numbers/limb_arithmetic.hpp)).

### Kalles Fraktaler 2+

[mathr.co.uk/kf](https://mathr.co.uk/kf/kf.html)

The manual of a well-known renderer, that supports many formulae, series approximation and Newton zooming. States that BLA is much better than series approximation, and lists renderers that have it.

**Not used**, except as background.

## Distance estimates

### Wikibooks, "Fractals/Iterations in the complex plane/demm"

[en.wikibooks.org](https://en.wikibooks.org/wiki/Fractals/Iterations_in_the_complex_plane/demm)

How to estimate the distance from a point to the boundary of the set. For exterior points it's `2.|z|.ln|z| / |dz/dc|`. There is also a method for interior points. *Partly read through a summary.*

**Used:** the derivative `dz/dc`, but to find the slope of the smooth depth instead of the distance. These are closely related, because the size of the slope is `2 / (distance.ln N)`. The slopes are used for shading, and don't depend on neighbouring pixels, so images can be shaded before they are finished. See `orbit_derivative` in [orbit.hpp](../include/orbit.hpp), which also uses the bilinear approximation, and `calculate_slope()` in [mandelbrot.cpp](../src/mandelbrot.cpp). Fractals that don't calculate slopes use the difference between neighbouring pixels instead. **Not used:** the distance itself, which could reveal filaments that are thinner than a pixel, and show which pixels need antialiasing; and the method for interior points.
