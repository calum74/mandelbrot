# Performance

This page records measurements of the algorithms, how their parameters were chosen, and
what was tried without success. The algorithms themselves are explained in the
[theory pages](README.md).

The measurements were made by Claude (Claude Opus 5.6, Anthropic) in December
2026 and January 2027. They were made at different times while the library was being
improved, on two computers, and sometimes when they were busy. **So only compare the
numbers within each table.**

## How to measure

The views are the bookmarks of `mandelbrot-qt`, which are in its `bookmarks.json`. Names
in *italics* are bookmarks. Build in Release mode, and run

```
bench_bookmarks bookmarks.json           # Individual points
bench_orbit_tree bookmarks.json          # The orbit tree, compared with points
bench_orbit_tree bookmarks.json size=1000 terms=8 samples=300
```

A pixel is *wrong* if its depth differs by more than 0.01 iterations from an orbit that
was calculated at full precision. In chaotic places, some pixels are wrong whatever we
do, because they are sensitive to any rounding.

## Summary

| Change | Effect |
|---|---|
| Bilinear approximation instead of one Taylor series per image | 4.5 times faster (28.5s to 6.3s), and far more accurate |
| The orbit tree, when both use the same SIMD | 2.2 to 2.7 times faster on average, with the same accuracy |
| Stopping the reference orbit at its period | Up to 2.3 times faster, but most views are within 10% |
| Copying symmetrical pixels | Rejected: slower on average, and less accurate |

## The orbit tree

### Compared with separate pixels

This is the fairest measure of how much is saved by sharing iterations. Both sides use
the same threads, SIMD, table and derivatives, and the only difference is
`tile_method::separate`, which calculates every pixel from the beginning.

Milliseconds using `mandelbrot-bench` with 8 threads, on an Intel Core i5-1240P at
1900x1200:

| View | Separate | Tree | Speedup |
|---|---|---|---|
| Whole set | 64 | 59 | 1.1 |
| Seahorse | 185 | 126 | 1.5 |
| Voyage | 732 | 572 | 1.3 |
| Flare | 161 | 56 | 2.9 |
| Just Julia | 1626 | 242 | 6.7 |
| Another cartwheel | 2556 | 705 | 3.6 |
| Flower | 816 | 101 | 8.1 |
| Tick Tock | 1468 | 349 | 4.2 |
| Deep e-244 | 483 | 297 | 1.6 |
| Cornflowers | 351 | 79 | 4.4 |
| Magnum Opus Ex | 1210 | 532 | 2.3 |
| Cubic Julia 2 | 1501 | 866 | 1.7 |

The average is 2.7, or 2.2 at 800x600. The accuracy is the same: for 200 random pixels in each of 48 views of up to
20,000 iterations, 0.56% were wrong using separate pixels, 0.52% using the tree and 0.53% using the usual calculation.

### Compared with individual points

`calculate_slope()` calculates one point at a time, without SIMD. This comparison
exaggerates how much is due to the tree, because the tree uses SIMD to finish its pixels.
(These times are from before it did. It has since become up to twice as fast.)

Measured on an Apple M4 with 10 threads, using all 105 bookmarks at 500x500. This
includes the reference orbit and calculating slopes.

| Views | Usual calculation | Orbit tree | Average speedup |
|---|---|---|---|
| All 105 | 114.2s | 33.6s | 4.0 |
| 87 of power 2 | 49.5s | 14.3s | 4.5 |
| 18 of powers 3-7 | 64.7s | 19.3s | 2.4 |

The average speedup is the geometric mean over the views, so isn't dominated by the slowest ones. The tree was faster in 104 views. The best was 65 times faster, and the worst was 3% slower.

As a control, the same code took 116.9s when the tolerance was 0, which stops it from
using most of the series. So the improvement comes from the series, and not from dividing
up the work differently.

The speedup increases with the size of the image, because more pixels share each tile. This is for the 30 views with up to 9000 iterations:

| Size | 125 | 250 | 500 | 1000 |
|---|---|---|---|---|
| Average speedup | 3.1 | 4.1 | 5.2 | 6.2 |

### Accuracy

Compared with orbits at full precision, for 300 random pixels in each of 85 views (up to 142,000 iterations, 200x200). A pixel is wrong if it differs by more than 0.01 iterations.

| | Wrong |
|---|---|
| Usual calculation | 1.03% |
| Orbit tree | 0.98% |

This difference is too small to be significant. In the views with the most wrong pixels, both calculations get a similar number wrong, which suggests that those pixels are chaotic, so are sensitive to any rounding.

### The number of terms and the size of tiles

Total time and geometric mean for the 67 views with up to 60,000 iterations, at 500x500. The first table splits down to 16 pixels, and the second uses 16 terms. This was before higher powers were made faster.

| Terms | 4 | 8 | 12 | **16** | 24 |
|---|---|---|---|---|---|
| Total | 23.4s | 15.1s | 11.3s | 10.6s | 10.1s |
| Mean | 181ms | 84ms | 58ms | 55ms | 54ms |

| Smallest tile (pixels) | 2 | 4 | 8 | 16 | **32** | 64 |
|---|---|---|---|---|---|---|
| Total | 17.1s | 15.0s | 15.0s | 10.6s | 10.5s | 10.7s |
| Mean | 93ms | 68ms | 68ms | 55ms | 51ms | 55ms |

Four terms, as in the original idea, aren't enough. A step with 16 terms takes 37ns, compared with about 7ns to iterate one pixel, so it's worthwhile for tiles of more than about 5 to 10 pixels.

Splitting into 2 instead of 4 made no significant difference. Neither did a tolerance of $2^{-30}$ or $2^{-48}$: these were 8% faster and 9% slower than $2^{-40}$, with 0.52% and 0.43% of pixels wrong instead of 0.44%.

### Finishing pixels using SIMD

After these measurements, tiles were split down to 32 pixels, and about 85% of the time
was spent on finishing the individual pixels. Using 4 lanes, an iteration takes about a
third of the time (2.7ns instead of 8.3ns). The improvement to whole images is smaller,
because each pixel has only about 110 iterations left, and is interrupted several times.
For this reason, we don't look for cycles in the first 256 iterations of a pixel. As
pixels became cheaper, it was better to stop splitting tiles at 64 pixels.

Total time, and the geometric mean of the speedups, at 500x500 relative to the tree without SIMD. The computer was slower than when the measurements above were made, so only compare the ratios.

| Views | Without | With | Total speedup | Average speedup |
|---|---|---|---|---|
| Up to 150,000 iterations (84 views, best of 3) | 44.4s | 23.0s | 1.9 | 1.6 |
| All (one run, which was noisy) | 60.1s | 38.0s | 1.6 | 1.4 |

The accuracy is unchanged: 0.53% of pixels were wrong with and without SIMD, for 200 random pixels in each of 57 views.

One of the 84 views was slower: *Flake*, by about 20%. Splitting down to 32 pixels avoids this, but the total speedup is then 1.7 instead of 1.9. *Cerebral Spin*, which has 500,000 iterations, was also about 15% slower, although most of its time is spent on the reference orbit.

These didn't help:

- **More lanes.** 8 to 24 lanes were slower than 4.
- **Fewer terms for small tiles.** Continuing below 32 pixels with 4, 8 or 12 terms was 24% to 42% slower on average. When 16 terms aren't enough, 8 are only enough for a much smaller tile.
- **BLA relative to the center of each tile.** Only 0.4% of the remaining pixel iterations were in runs of at least 8 that would be linear, so there's almost nothing to skip.
- **Reusing the tree when zooming.** Tiles were only 15% of the time before SIMD, and the root was less than 1%. A zoom of 2 would only keep about a quarter of them.

### Keeping the lanes busy

An iteration using perturbation took 30 cycles, which is twice as long as its arithmetic. There were two reasons:

- A mask was used to go back to the start of the reference orbit. So the position in the reference orbit depended on the entire iteration, and the next value couldn't be loaded until it had finished. Now this is a branch, which is rarely taken (0.8% of iterations in *Voyage*) so is predicted correctly.
- The values of the reference orbit were stored in an array one at a time, and then loaded as a vector, which stalls. Now the lanes use explicit vector types, and stay in registers. Neither change helps much without the other.

An iteration now takes 14 cycles, and the results are identical. The total time of 85 views of up to 150,000 iterations at 500x500 fell from 15.2s to 13.0s. Splitting down to 128 pixels instead of 64 made no difference, and 256 was slower.

### Stopping for bilinear steps

The loop stops all of the lanes when one of them could use a step from the `bilinear_table`. In *Deep e-244* 81% of calls only did one iteration, for two reasons:

- Often there was no step, because steps only start at every 4th iteration, or $\varepsilon$ was too large. Now `bilinear_table::has_step()` is tested before stopping.
- A step often ends by going back to the start of the reference orbit, where the next step is one iteration away. Now `check()` does that iteration itself.

This only saves 3% in *Deep e-244* (335ms to 324ms using one thread), and about 9% in a cubic Julia set. The results are identical.

Imagina takes 189ms in the same place. It isn't due to these:

| Tried | Result |
|---|---|
| A tolerance of $2^{-24}$ like Imagina, instead of $2^{-40}$ | 7% faster, but 0.53% of pixels are wrong by more than an iteration, instead of 0.03% |
| Not calculating the derivative in the loop | 2% faster |
| Flushing denormal numbers to 0 | 3% faster |
| Keeping neighbouring pixels together in the lanes | Slower |
| Imagina without its "AT", which iterates an entire period as $z^2+c$ | Imagina takes the same time |

Imagina does more vector iterations and steps for each pixel (39.5 instead of 28), but all 4 lanes are at the same position in the reference orbit, so steps are also vectorized, and nothing is done one lane at a time. Here the lanes are independent, and about half of the time is spent outside the loop. Independent lanes are much better when there are few steps.

Vectorizing the steps doesn't help, because independent lanes are hardly ever ready at the same time. A prototype, which wasn't kept, used steps without leaving the loop. Using one thread:

| | Lanes for each step | *Deep e-244* | *Magnum Opus Ex* | Cubic Julia set | *Voyage* |
|---|---|---|---|---|---|
| One lane at a time, using `check()` | 1 | 325ms | 817ms | 1319ms | 610ms |
| A different step for each lane | 1.1 | 405ms | 885ms | 1580ms | 608ms |
| The same step for all lanes at the same position | 1.1 | 391ms | 859ms | 1497ms | 613ms |
| Also starting 4 pixels at the same time | 2.2 | 329ms | 786ms | 1609ms | 837ms |

Starting 4 pixels together makes lanes wait for the slowest one, which costs more than it saves nearly everywhere.

### Starting pixels together

The prototype above waited for 4 lanes to be free. A different way of starting pixels together
worked better. This and two other changes made separate pixels up to 2.8 times faster than only using independent lanes:

- **Starting together.** `pixel_lanes::iterate_together()` keeps 2x2 pixels at the same position in the reference orbit
  until they separate, and then they use independent lanes. Steps from the `bilinear_table` are vectorized. This also
  helps the tree, by up to 24% in the cubic Julia set.
- **Scaled starts.** In deep views, epsilon is divided by a power of 2 until it's large enough for a `double`, instead of
  using `high_exponent_real`. Previously, pixels that started or became too small were finished without SIMD.
- **Flushing denormal numbers to 0**, see [flush_denormals.hpp](../include/flush_denormals.hpp). This saves about 35% (excluding the reference orbit) in
  *Magnum Opus Ex* and 20% in *Deep e-244*, or 13% in *Deep e-244* when using the tree.

### Shallow views

In shallow views, a `double` is accurate enough to calculate $z \rightarrow z^N + c$ without a reference orbit, and BLA skips almost nothing. So `pixel_lanes::iterate_directly()` does this instead, if pixels are at least $2^{-33}$ apart. An iteration takes 8 cycles instead of 30 (or 14 since [the improvement above](#keeping-the-lanes-busy)), because it doesn't need to load the reference orbit, or test whether to go back to its start. The tiles still use perturbation. The state of a pixel is also a valid perturbation from the start of the reference orbit, where $z_0=0$, so looking for cycles and calculating slopes is the same as before.

Milliseconds at 800x600 using 8 threads, measured using `mandelbrot-bench`:

| View | Radius | With perturbation | Directly |
|---|---|---|---|
| Whole set | 1.25 | 23 | 15 |
| Seahorse | 4.7e-4 | 38 | 24 |
| Voyage | 4.1e-6 | 250 | 126 |

The limit is due to accuracy, not speed. In 33 places, with 400 random pixels in each, and without using series so that entire orbits are calculated directly:

| Distance between pixels | Wrong with perturbation | Wrong directly |
|---|---|---|
| $2^{-30}$ | 320 | 302 |
| $2^{-32}$ | 361 | 348 |
| $2^{-34}$ | 579 | 577 |
| $2^{-35}$ | 25 | 697 |

Above a radius of 2.2e-9, the reference orbit is also calculated using a `double`, so perturbation isn't any more accurate. The last row is below this. When using series, the difference is smaller (28 and 73 in the last row) because the tiles calculate the first part of each orbit.

## The tolerance of bilinear approximation

Times are the total for images of 100x100 pixels, using 8 threads. BLA was first added after a Taylor series, whose limits were the original, loose ones. Wrong pixels are from 48 views of up to 60,000 iterations, and times are from 105 views.

| Tolerance | Wrong pixels | Time |
|---|---|---|
| No BLA (Taylor series only) | 5.7% | 37.7s |
| 2^-24 | 8.8% | |
| 2^-32 | 6.5% | |
| 2^-36 | 6.0% | 15.2s |
| **2^-40** | 5.9% | 15.7s |
| 2^-44 | 5.8% | |

These are all views of the usual Mandelbrot set. Powers 3 and 7 were measured without the Taylor series, in 9 chaotic views: 0.4% to 2.3% of pixels were wrong using plain perturbation, 0.9% to 4.4% using BLA at 2^-40, and 8% to 63% at 2^-24.

## Replacing the Taylor series

The library used to calculate one Taylor series for each reference orbit, and up to 3x3
reference orbits for each image. The series skipped the first iterations of every pixel.

Most of the wrong pixels above were caused by the Taylor series. Making its limits much stricter fixed this, but then BLA alone was usually just as good. "Deep" views have a radius below 1e-240.

| Calculation | Wrong, power 2 | Wrong, powers 3-7 | Time, 101 views | Time, 4 deep views |
|---|---|---|---|---|
| Original series | 5.7% | 17.7% | 28.5s | 11.0s |
| Original series + BLA | 5.9% | 17.5% | 6.5s | 9.9s |
| Strict series + BLA | 0.4% | 2.7% | 7.5s | 10.6s |
| Strict series + extended BLA | 0.4% | 2.6% | 7.5s | 1.3s |
| Extended BLA, 3x3 reference orbits | 0.5% | 2.7% | 6.2s | 1.3s |
| **Extended BLA, one reference orbit** | 0.6% | 3.0% | 6.3s | 1.2s |

"Extended" BLA also skips iterations while epsilon is too small for a `double`. The table still contains `double`s, because each step can multiply epsilon by up to about 10^300, so a few steps are enough to bring it into range.

We chose the last row, because it's the simplest and needs the least memory. This was later superseded by the orbit tree, but is still how points are calculated individually. The drawback is that some views with few iterations, or high powers, are slower: 15 of the 101 views took over 25% longer than with the strict series, but 41 were over 25% faster.

## Reference orbits

**Stopping at the period** saves a lot of high precision arithmetic in some views:
*Magnum Opus Ex* took 0.72s instead of 1.65s at 800x600, but most views were within 10%
of what they were.

**Reducing the precision.** The reference orbit doesn't need the same precision everywhere. An error in one of its values is equivalent to moving `c` by the error divided by `dz/dc`, which grows from 1 to about 1/radius. See [the theory](theory.md#the-precision-of-the-reference). In a view with a radius of 1e-943, the numbers shrink from 52 to 25 words, and calculating the reference orbit takes a third less time. We haven't looked for whether this has been described elsewhere.

### Long steps

Near a minibrot, the reference orbit passes extremely close to 0, and BLA can't skip over this. The orbit is divided into long pieces which aren't aligned to powers of 2, so each needed many small steps. The table also contains steps of any length that start immediately after the closest approaches to 0. In one view with a radius of 5e-244 and a period of 2739, this reduced the steps per pixel from 548 to 133, and the time from 0.45s to 0.10s. Most views don't have any of these steps, and take the same time as before.

## Copying symmetrical pixels

Views around a minibrot are [approximately symmetrical](symmetry.md), so pixels can be
copied instead of calculated. This was tried, and was removed in January 2027.

### With the orbit tree

In a spot check of 35 bookmarks at 1100x760 with 10 threads, the tree took 19.2s without symmetry and 28.9s with it. It was over 10% slower in 12 views (*Magnum Opus Ex* took 3.6s instead of 1.4s), and over 10% faster in 7 (*Wireframe* took 1.1s instead of 2.1s). Finding a symmetry often takes longer than the tree needs to calculate the whole image.

### Instead of the orbit tree

Milliseconds using `mandelbrot-bench` with 10 threads, on an Apple M4 at 1900x1200.
*Separate* is `tile_method::separate`, as [above](#compared-with-separate-pixels). The last
two columns calculate individual points without SIMD, as used by `view` when the tree is
turned off.

| View | Tree | Separate | Points | Points, with symmetry | Copied |
|---|---|---|---|---|---|
| Whole set | 43 | 47 | 661 | 660 | 0 |
| Seahorse | 91 | 137 | 1199 | 1206 | 0 |
| Voyage | 383 | 581 | 2092 | 2082 | 0 |
| Flare | 39 | 111 | 1186 | 1182 | 0 |
| Just Julia | 166 | 1102 | 3963 | 2146 | 48% |
| Another cartwheel | 472 | 1718 | 5456 | 3809 | 32% |
| Flower | 61 | 549 | 2406 | 2163 | 13% |
| Tick Tock | 218 | 971 | 3712 | 2149 | 49% |
| Deep e-244 | 197 | 280 | 1182 | 1601 | 0 |
| Cornflowers | 55 | 218 | 1276 | 1281 | 0 |
| Magnum Opus Ex | 376 | 749 | 2014 | 2041 | 0 |
| Cubic Julia 2 | 582 | 956 | 4439 | 4403 | 0 |

- Only 4 of the 12 views had pixels that could be copied. These were 1.1 to 1.8 times faster than without symmetry, but still 8 to 35 times slower than the tree.
- Using SIMD as well wouldn't be enough. Even if copies were free, *separate* would take about 570ms in Just Julia, compared with 166ms for the tree.
- In *Deep e-244*, looking for a symmetry took 0.4s and didn't find one that could be used.
- Copies are less accurate. At 800x600, compared with calculating every pixel in the same place, 15% of pixels in Just Julia and 13% in Another cartwheel differed by more than 1 iteration. In Tick Tock it was 0.001%.
