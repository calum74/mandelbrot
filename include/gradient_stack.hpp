// Maps depths to colours, where the gradient can change at certain depths.

#pragma once
#include <vector>

namespace fractals {
/*
  The colour of a depth is depth/gradient + offset.

  Zooming in reaches greater depths, which need a larger gradient. Changing the
  gradient of the whole image would change every colour, so instead, each new
  gradient only applies above a certain depth. Its offset makes the colours
  continuous there.
*/
class gradient_stack {
public:
  struct result {
    double value;    // The position in the palette
    double gradient; // The gradient at this depth
  };

  // The defaults apply below the first depth that was pushed
  result map_iteration(double iteration, double default_gradient,
                       double default_offset) const;

  // Changes the gradient above `iteration`. Forgets any changes that were deeper.
  void push(double iteration, double new_gradient, double default_gradient,
            double default_offset);
  void clear();

private:
  struct entry {
    double iteration;
    double gradient;
    double offset;
  };
  std::vector<entry> stack;
};
} // namespace fractals
