# Contributing

Contributions are welcome, including bug reports, corrections to the documentation, new
fractals and faster algorithms. **Contributions written with the help of AI are welcome
too**, see [below](#using-ai).

This repository contains the library. For the menus and windows of the desktop
application, go to [mandelbrot-qt](https://github.com/calum74/mandelbrot-qt).

## Getting started

Read [the architecture](doc/architecture.md) to find your way around, and
[the theory](doc/theory.md) if you want to change an algorithm. For a large change,
please open an issue first, so that we can agree on the approach.

## Building and testing

You need CMake 3.21 and a compiler that supports C++23.

```
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --parallel 4 --output-on-failure
```

Use a Release build, because the tests are very slow without optimization. They take
about half a minute.

## Making a change

- **Keep pull requests small**, with one purpose each. Explain why the change is needed.
- **Add a test** for a bug fix or a new feature. All tests must pass.
- **Numerical changes need evidence of their accuracy.** Compare with orbits at full
  precision, as in [accuracy_tests.cpp](test/accuracy_tests.cpp).
- **Changes for speed need measurements**, before and after, on the same computer. Use
  `bench_bookmarks` or `bench_orbit_tree`, see
  [Performance](doc/performance.md#how-to-measure). Try several views, because what
  helps one can slow down another.
- **Applications embed this library.** Avoid changing the functions that they use, such
  as those of `AnimatedRenderer`, and mention it if you have to. Bookmarks that were
  saved by older versions must still work.

## Style

- Follow the code around you. Names are `lower_case_with_underscores`. Please don't
  reformat code that you aren't changing.
- Start each file with a comment that says what it's for. Comment public classes and
  functions, including units, ownership and threads if they aren't obvious.
- Comments should explain why, and not repeat the code. Don't leave code commented out,
  or keep code that isn't used.
- Write in plain English. If you're unsure whether something is true, say so.

## Documentation

- Explanations of algorithms go in the [theory pages](doc/README.md), using their
  [notation](doc/theory.md#notation). Say whether each claim is proved, argued or
  measured.
- Measurements, and things that didn't work, go in [Performance](doc/performance.md).
- Add the sources of your ideas to [References](doc/references.md).
- Unfinished articles go in [doc/drafts](doc/drafts/README.md).

## Using AI

AI has helped to develop this library, and we judge contributions by their quality and
not by how they were made. We ask that you:

- **Say so**, in the pull request or the commit message, for example with a
  `Co-Authored-By` line.
- **Understand it.** You are responsible for what you submit, and should be able to
  explain it and answer questions about it.
- **Run it.** Build it, run the tests, and look at some images. Don't report a test or a
  measurement that wasn't really done.
- **Check its facts.** AI can invent references and results. Open every link that you
  add.
- **Check where it came from.** See the next section.

## License

By contributing, you agree that your work is published under the
[MIT License](LICENSE), and confirm that you have the right to do this.

Don't copy code that has an incompatible license. In particular, several of the
renderers listed in [References](doc/references.md) use the GPL. You can learn from their
ideas, but write your own code.
