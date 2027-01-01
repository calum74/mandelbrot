// The radius of a view, which can be too small for a double.

#pragma once
#include "number_cast.hpp"
#include <iostream>
#include <string>

namespace numbers
{
    // A positive number that is stored as its natural logarithm, so can have any
    // size, but is only approximate.
    class radius
    {
    public:
        radius(); // 1
        struct from_ln{};

        radius(double ln_r_value, from_ln);
        explicit radius(double value);

        double to_double() const;
        double ln_r() const;
    private:
        double ln_r_value;
    };

    radius operator*(radius a, radius b);
    radius operator/(radius a, radius b);

    bool operator<(radius a, radius b);
    bool operator<=(radius a, radius b);
    bool operator>(radius a, radius b);
    bool operator>=(radius a, radius b);
    bool operator==(radius a, radius b);
    bool operator!=(radius a, radius b);

    // Outputs the radius in scientific format
    std::ostream & operator<<(std::ostream &os, radius r);

    // Formats the radius with a fixed number of decimal places, e.g. "2.0e0"
    std::string to_string(radius r, int decimals);

    template<real From>
    struct number_cast_t<radius, From>
    {
        static radius cast(const From&x) {
            return {log(x), radius::from_ln{}};
      }
    };

    double log(radius r);
    double to_double(radius r);
    std::pair<double, int> mantissa_exponent(radius);

    template<> struct number_traits<radius>
    {
        static constexpr bool is_number = true;
        static constexpr bool is_native = false;
        static constexpr bool is_floating_point = true;
        static constexpr bool is_real = true;
    };
}
