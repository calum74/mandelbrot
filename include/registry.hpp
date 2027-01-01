// The list of fractals offered by an application.

#pragma once

#include <memory>
#include <string>
#include <vector>

namespace fractals {

class fractal;

class Registry {
public:
  virtual ~Registry() = default;
  virtual void add(const fractal &) = 0;

  // The names and fractals, in the order that they were added
  virtual std::vector<
      std::pair<std::string, const fractals::fractal &>>
  listFractals() const = 0;

  // Returns the first fractal if the name isn't found, or null if there aren't any
  virtual const fractal *lookup(const std::string &name) const = 0;
};

// Creates an empty registry, see register_fractals()
std::unique_ptr<Registry> make_registry();

} // namespace fractals

// Adds all of the fractals in this library
void register_fractals(fractals::Registry &);
