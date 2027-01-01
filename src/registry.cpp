// Implements Registry.

#include "registry.hpp"
#include "fractal.hpp"
#include "mandelbrot.hpp"

#include <string>

namespace {
using namespace fractals;

class RegistryImpl : public Registry {
  void add(const fractal &f) override {
    fractals.push_back(
        std::pair<std::string, const fractal &>{f.name(), f});
  }

  std::vector<std::pair<std::string, const fractals::fractal &>>
      fractals;

  const fractal *lookup(const std::string &query) const override {
    if (fractals.empty())
      return {};
    // Old bookmarks contain this, because it was misspelled until 2027
    const std::string &corrected = query == "Mandelbox (power 5)"
                                       ? mandelbrot5_fractal.name()
                                       : query;
    for (auto &[name, fractal] : fractals) {
      if (name == corrected)
        return &fractal;
    }
    return &fractals.front().second;
  }

  std::vector<std::pair<std::string, const fractals::fractal &>>
  listFractals() const override {
    return fractals;
  }
};
} // namespace

std::unique_ptr<fractals::Registry> fractals::make_registry() {
  return std::make_unique<RegistryImpl>();
}
