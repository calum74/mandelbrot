// Shallow clones for powers 6 and 7, see shallow_clone_impl.hpp

#include "shallow_clone_impl.hpp"

template std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone<6>(const view_coords &,
                                        std::atomic<bool> &);

template std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone<7>(const view_coords &,
                                        std::atomic<bool> &);
