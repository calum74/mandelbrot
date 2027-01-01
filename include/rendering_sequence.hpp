// The order of calculating the pixels in an image, where the resolution gradually
// increases.

#pragma once

#include <atomic>
#include <vector>

namespace fractals {
/*
  Visits all points (x,y) in the region of size w*h, once each.

  The first layer visits the points where x and y are multiples of `stride`, which
  must be a power of 2. Each of the following layers has half the stride of the
  last one, and skips the points that were already visited.
*/
class rendering_sequence {
public:
  rendering_sequence() = default; // Invalid state do not use
  rendering_sequence(int w, int h, int stride);

  // Gets the next pixel in the sequence. `out_stride` is the stride of its layer,
  // and `out_stride_changed` is set if this is the start of another layer.
  // Returns true if succeeded, or false if the sequence is done
  // We can call next() multiple times at the end
  bool next(int &out_x, int &out_y, int &out_stride, bool &out_stride_changed);

private:
  // Visit all points using the stride
  bool next0(bool &out_stride_changed);

  bool already_done_in_previous_layer() const;

  int width, height;
  int x, y; // Current
  int initial_stride;
  int stride;
};

/*
  Calculates all points in a rendering_sequence using several threads.
*/
class async_rendering_sequence {
public:
  async_rendering_sequence(int w, int h, int stride);

  // Returns when everything has been calculated, or soon after `stop` is set.
  // Uses all of the cores if `threads` is 0.
  void calculate(int threads, std::atomic<bool> &stop);

protected:
  // Called from several threads
  virtual void calculate_point(int x, int y, int stride) = 0;

  // Called once for each layer, while no threads are fetching points. Other
  // threads can be calculating points in the next layer.
  virtual void layer_complete(int stride, std::atomic<bool> &stop) = 0;

  int width, height, stride;
};

} // namespace fractals
