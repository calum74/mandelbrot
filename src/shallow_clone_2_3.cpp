// Shallow clones for powers 2 and 3, see shallow_clone_impl.hpp

#include "shallow_clone_impl.hpp"

template std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone<2>(const view_coords &,
                                        std::atomic<bool> &);

template std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone<3>(const view_coords &,
                                        std::atomic<bool> &);
