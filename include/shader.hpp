// Converts depths and slopes to colours.

#pragma once
#include "rgb.hpp"

#include <vector>
#include <memory>

namespace fractals {

// A direction in 3D. The image is in the (x,y) plane, and z points towards the
// viewer.
struct unit_vector {
  double x, y, z;
};

// `elevation_radians` is the angle above the image
unit_vector spherical_to_cartesian(double direction_radians,
                                   double elevation_radians);

// The brightness of a surface whose height is proportional to the depth. (dx,dy) is
// the slope of the depth, which is divided by the gradient so that the shadows
// match the colours. Only shines on surfaces that face the light.
double calculate_brightness(double dx, double dy, double colour_gradient,
                            double ambient_brightness, double source_brightness,
                            const unit_vector &light_source);

// Chooses random colours. The same seed always gives the same colours.
std::vector<RGB> generate_colours(int size, int seed);

// Interpolates between colours[index] and the next one, repeating the palette as
// needed. `index` must not be negative. Multiplies each component by `brightness`,
// up to a maximum of 255.
RGB get_colour_from_index(const std::vector<RGB> &colours, double index, double brightness);

struct view_parameters;
struct shader_parameters;

// Chooses the colours of an image. Not threadsafe, except that several threads can
// get colours at the same time.
class shader {
public:
  virtual ~shader() = default;

  // Chooses different colours
  virtual void randomize() = 0;

  virtual void resetGradient() = 0;

  // Sets the gradient to suit an image with this range of depths
  virtual void setRange(double min, double max) = 0;

  // If automatic gradient is on, sets the gradient for depths above `max`, keeping
  // the colours of anything shallower. See gradient_stack.
  virtual void maybeUpdateRange(double min, double max) = 0;

  // Gets the colour of a pixel, where (dx,dy) is the slope of its depth, for drawing
  // shadows. A depth of 0 is black.
  virtual RGB operator()(double depth, double dx, double dy) const = 0;
  virtual RGB operator()(double depth) const = 0;

  // load() only changes the colour scheme and the gradient, because the other
  // settings are preferences. save() includes everything.
  virtual void load(const view_parameters &) = 0;
  virtual void save(view_parameters &) const = 0;
  virtual void setParameters(const shader_parameters &) = 0;
  virtual void getParameters(shader_parameters &params) = 0;
};

std::unique_ptr<shader> make_shader();

} // namespace fractals
