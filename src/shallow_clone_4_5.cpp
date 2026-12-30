// Shallow clones for powers 4 and 5, see shallow_clone_impl.hpp

#include "shallow_clone_impl.hpp"

template std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone<4>(const view_coords &,
                                        std::atomic<bool> &);

template std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone<5>(const view_coords &,
                                        std::atomic<bool> &);
