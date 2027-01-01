# Mandelbrot

A very fast C++ library for calculating the Mandelbrot set, as deep as a radius of
10<sup>-10000</sup>.

![A view of the Mandelbrot set, surrounded by spines](doc/myosis.jpg)

*A view with a radius of 3e-61, calculated and coloured by this library.*

This repository contains the library and its documentation. Other projects include

- [mandelbrot-web](https://www.calumgrant.net/mandelview) for the web ([source code](https://github.com/calum74/mandelbrot-web))
- [mandelbrot-qt](https://github.com/calum74/mandelbrot-qt) for the desktop
- [mandelbrot-bench](https://github.com/calum74/mandelbrot-bench) a benchmarks suite comparing different engines.

## Features

- Mandelbrot sets $z \to z^n + c$, for powers from 2 to 7
- Uses a bespoke orbit-tree algorithm that's over over 2x faster than bilinear approximation ([performance](doc/performance.md)) and about 2x faster than any other library on average ([mandelbrot-bench](https://github.com/calum74/mandelbrot-bench))
- Smooth colours and shadows
- Scrolling, zooming, rotating and animation, while images are calculated in the
  background
- Finds the center of symmetrical views, and similar views that are faster to calculate
- You can [add your own fractals](doc/architecture.md#adding-a-fractal)
- No dependencies apart from the C++ standard library

## How it works

Each link explains the mathematics and the algorithm.

- [Perturbation](doc/theory.md#perturbation) calculates one *reference orbit* using
  high precision, and everything else relative to it using a fast `double`.
  [Rebasing](doc/theory.md#rebasing) lets one reference orbit serve the entire image.
- [Bilinear approximation](doc/bilinear.md) skips thousands of iterations in one step.
- The [orbit tree](doc/orbit_tree.md) shares iterations between neighbouring pixels. It
  approximates a tile of the image by a series, and splits the tile when that becomes
  inaccurate.
- [Interior detection](doc/orbit_tree.md#points-inside-the-set) proves that points are
  in the set, without waiting for the maximum number of iterations.

## Building

You need CMake 3.21 and a compiler that supports C++23.

```
git clone https://github.com/calum74/mandelbrot.git
cd mandelbrot
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --parallel 4
```

Always use a Release build, because it's slow without optimization.

## Using the library

Add this repository to your project, for example as a submodule. Then in your
`CMakeLists.txt`:

```cmake
set(CMAKE_CXX_STANDARD 23)
add_subdirectory(mandelbrot/src)
target_link_libraries(your_application mandelbrot)
```

This program draws the Mandelbrot set using text:

```cpp
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"

#include <atomic>
#include <iostream>

int main() {
  constexpr int width = 78, height = 24;
  auto factory = mandelbrot_fractal.create();
  auto coords = factory->initial_coords(); // Position, radius and iterations
  coords.r = 1.25;
  coords.pixel_aspect = 2;                 // Characters are taller than they are wide

  std::atomic<bool> stop = false; // Set this from another thread to cancel
  auto calculation = factory->create(coords, width, height, stop);

  for (int y = 0; y < height; ++y) {
    for (int x = 0; x < width; ++x) {
      double depth = calculation->calculate(x, y); // 0 if it's in the set
      std::cout << (depth == 0 ? '#' : depth > 8 ? '+' : depth > 4 ? '.' : ' ');
    }
    std::cout << '\n';
  }
}
```

For a real application, use `AnimatedRenderer` from
[animated_renderer.hpp](include/animated_renderer.hpp). It calculates images in the
background, and looks after navigation, animation and colours. For using orbits and
high precision numbers directly, see [tutorial.cpp](test/tutorial.cpp).

## Documentation

- [Documentation](doc/README.md): start here to understand the algorithms
- [Architecture](doc/architecture.md): the main files and classes, and threads
- [Performance](doc/performance.md): measurements
- [References](doc/references.md): where the algorithms come from

## Contributing

Contributions are welcome, including ones that were written with AI. See
[CONTRIBUTING.md](CONTRIBUTING.md).

## Credits

Originally written by Calum Grant, and greatly improved with the help of Claude (Anthropic), which implemented and
extended many of the algorithms, found SIMD optimisations, wrote the mathematical proofs and generated measurements in the documentation.

Orbit splitting was invented by Calum Grant but the idea had already been found by Hastings Greer. Claude made it practical by recognising that 16 series terms were needed and how to incorporate bilinear approximation to make it faster.

The library builds on the work of many others, in particular K. I. Martin
(perturbation), Zhuoran (rebasing), Claude Heiland-Allen (bilinear approximation) and
Hastings Greer (rebasing series). See [References](doc/references.md).

Qt application written by Calum Grant, iOS and web application generated by Claude.

Basically since fractals aren't actually my job, I swallowed my pride and let Claude polish my unfinished work. I think it did a good job.

## License

[MIT](LICENSE)
