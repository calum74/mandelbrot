// Finds high percentiles of a sequence.

#pragma once
#include <algorithm>

namespace fractals {
// Returns the item that is larger than a proportion p of the others, for example
// 0.999. Reorders the items. There must be at least one. This takes O(n + k log n)
// for the k-th largest item, so is fast for high percentiles.
template <typename It, typename Cmp> It top_percentile(It first, It last, double p, Cmp cmp = std::less<typename It::value_type>()) {
  std::make_heap(first, last, cmp);
  int to_skip = std::distance(first, last) * (1.0 - p);
  for (int i = 0; i <= to_skip; ++i, --last)
    std::pop_heap(first, last, cmp);
  return last;
}
} // namespace fractals
