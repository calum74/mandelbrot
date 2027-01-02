# Documentation

If you want to **use the library**, start with the [README](../README.md) and
[tutorial.cpp](../test/tutorial.cpp), and then read the
[architecture](architecture.md).

If you want to **understand the algorithms**, read the theory pages in this order.
They share one [notation](theory.md#notation).

1. [Theory](theory.md): escape times, perturbation, rebasing and precision. The
   other pages depend on this one.
2. [Bilinear approximation](bilinear.md): skipping many iterations at once.
3. [The orbit tree](orbit_tree.md): sharing iterations between pixels, and proving
   that points are inside the set.
4. [Symmetry](symmetry.md): the size and position of minibrots, and why views around
   them are symmetrical.
5. [Shallow clones](shallow_clones.md): finding a similar view that needs fewer
   iterations.

Reference:

- [Architecture](architecture.md): the main files and classes, threads, and how to
  add a fractal.
- [Performance](performance.md): measurements, why the parameters were chosen, and
  what didn't help.
- [References](references.md): where the algorithms come from.
- [Contributing](../CONTRIBUTING.md)
- [Drafts](drafts/README.md): unfinished and abandoned articles.
